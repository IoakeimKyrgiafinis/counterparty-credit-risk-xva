#include "ccr/calib/g2pp_calibrator.hpp"
#include "ccr/curve/discount_curve.hpp"
#include "ccr/exposure/mtm_cube.hpp"
#include "ccr/exposure/report.hpp"
#include "ccr/market/dates.hpp"
#include "ccr/market/eris_curve.hpp"
#include "ccr/market/market_data.hpp"
#include "ccr/math/normal.hpp"
#include "ccr/math/sobol.hpp"
#include "ccr/model/bachelier.hpp"
#include "ccr/model/g2pp.hpp"
#include "ccr/sim/g2pp_simulator.hpp"
#include "ccr/trade/european_swaption.hpp"
#include "ccr/trade/interest_rate_swap.hpp"

#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace py = pybind11;
using namespace ccr;

PYBIND11_MODULE(_ccr, m) {
    m.doc() = "ccr: counterparty exposure and XVA engine (C++20 core)";

    m.def("norm_cdf", &math::norm_cdf);
    m.def("inv_norm_cdf", &math::inv_norm_cdf);

    // n x dims block of (optionally shifted) Sobol points.
    m.def(
        "sobol",
        [](std::size_t n, std::size_t dims, std::uint64_t seed) {
            math::SobolSequence seq(dims, seed);
            std::vector<std::vector<double>> out(n);
            for (auto& row : out) row = seq.next();
            return out;
        },
        py::arg("n"), py::arg("dims"), py::arg("seed") = 0);

    // ---- curve ------------------------------------------------------------------------------
    py::class_<curve::DiscountCurve>(m, "DiscountCurve")
        .def(py::init<std::vector<double>, std::vector<double>>(), py::arg("times"), py::arg("dfs"))
        .def_static(
            "from_zero_rates",
            [](std::vector<double> t, const std::vector<double>& z) { return curve::DiscountCurve::from_zero_rates(std::move(t), z); },
            py::arg("times"), py::arg("zero_rates"))
        .def("df", &curve::DiscountCurve::df, py::arg("t"))
        .def("zero_rate", &curve::DiscountCurve::zero_rate, py::arg("t"))
        .def("fwd", &curve::DiscountCurve::fwd, py::arg("t"))
        .def("fwd_rate", &curve::DiscountCurve::fwd_rate, py::arg("t1"), py::arg("t2"))
        .def_property_readonly("times", &curve::DiscountCurve::times)
        .def_property_readonly("dfs", &curve::DiscountCurve::dfs);

    m.def(
        "bootstrap_par_curve",
        [](const std::vector<double>& tenors, const std::vector<double>& ys, int freq) {
            return curve::bootstrap_par_curve(tenors, ys, freq);
        },
        py::arg("tenors"), py::arg("par_yields"), py::arg("coupon_freq") = 2);
    m.def(
        "load_par_curve_csv",
        [](const std::string& path) {
            const auto q = market::load_par_curve_csv(path);
            py::dict d;
            d["tenors"] = q.tenors;
            d["par_yields"] = q.par_yields;
            return d;
        },
        py::arg("path"));
    m.def(
        "load_swaption_vols_csv",
        [](const std::string& path) {
            py::list out;
            for (const auto& q : market::load_swaption_vols_csv(path)) {
                py::dict d;
                d["expiry"] = q.expiry;
                d["tenor"] = q.tenor;
                d["normal_vol_bp"] = q.normal_vol_bp;
                d["count"] = q.count;
                out.append(d);
            }
            return out;
        },
        py::arg("path"));

    m.def(
        "load_eris_discount_factors",
        [](const std::string& path) {
            const auto e = market::load_eris_discount_factors(path);
            py::dict d;
            d["valuation_date"] = market::to_iso(e.valuation_date); // "YYYY-MM-DD"
            d["times"] = e.times;                                   // ACT/365F years from valuation_date, > 0
            d["dfs"] = e.dfs;
            d["curve"] = e.curve();
            return d;
        },
        py::arg("path"));
    // ACT/365F year fraction between two "YYYY-MM-DD" dates (negative if d1 < d0).
    m.def(
        "act365f",
        [](const std::string& d0, const std::string& d1) {
            return market::act365f(market::parse_iso_date(d0), market::parse_iso_date(d1));
        },
        py::arg("d0"), py::arg("d1"));

    // ---- model ------------------------------------------------------------------------------
    py::class_<model::G2ppParams>(m, "G2ppParams")
        .def(py::init([](double a, double b, double sigma, double eta, double rho) {
                 model::G2ppParams p{a, b, sigma, eta, rho};
                 p.validate();
                 return p;
             }),
             py::arg("a"), py::arg("b"), py::arg("sigma"), py::arg("eta"), py::arg("rho"))
        .def_readwrite("a", &model::G2ppParams::a)
        .def_readwrite("b", &model::G2ppParams::b)
        .def_readwrite("sigma", &model::G2ppParams::sigma)
        .def_readwrite("eta", &model::G2ppParams::eta)
        .def_readwrite("rho", &model::G2ppParams::rho)
        .def("__repr__", [](const model::G2ppParams& p) {
            return "G2ppParams(a=" + std::to_string(p.a) + ", b=" + std::to_string(p.b) + ", sigma=" +
                   std::to_string(p.sigma) + ", eta=" + std::to_string(p.eta) + ", rho=" + std::to_string(p.rho) + ")";
        });

    py::class_<model::G2pp>(m, "G2pp")
        .def(py::init<curve::DiscountCurve, model::G2ppParams>(), py::arg("curve"), py::arg("params"))
        .def_property_readonly("params", &model::G2pp::params)
        .def("V", &model::G2pp::V, py::arg("t"), py::arg("T"))
        .def("zcb", &model::G2pp::zcb, py::arg("t"), py::arg("T"), py::arg("x") = 0.0, py::arg("y") = 0.0)
        .def(
            "zbo",
            [](const model::G2pp& g, double T, double S, double K, bool is_call) { return g.zbo(T, S, K, is_call); },
            py::arg("T"), py::arg("S"), py::arg("K"), py::arg("is_call") = true)
        .def("caplet", &model::G2pp::caplet, py::arg("T1"), py::arg("T2"), py::arg("delta"), py::arg("K"),
             py::arg("is_cap") = true, py::arg("notional") = 1.0)
        .def(
            "swaption",
            [](const model::G2pp& g, double expiry, const std::vector<double>& pay_times,
               const std::vector<double>& accruals, double strike, bool payer, double notional) {
                model::SwaptionSpec s;
                s.expiry = expiry;
                s.pay_times = pay_times;
                s.accruals = accruals;
                s.strike = strike;
                s.payer = payer;
                s.notional = notional;
                return g.swaption(s);
            },
            py::arg("expiry"), py::arg("pay_times"), py::arg("accruals"), py::arg("strike"), py::arg("payer") = true,
            py::arg("notional") = 1.0)
        .def(
            "swaption_regular",
            [](const model::G2pp& g, double expiry, double tenor, double strike, bool payer, int freq, double notional) {
                return g.swaption(model::SwaptionSpec::regular(expiry, tenor, strike, payer, freq, notional));
            },
            py::arg("expiry"), py::arg("tenor"), py::arg("strike"), py::arg("payer") = true, py::arg("fixed_freq") = 1,
            py::arg("notional") = 1.0)
        .def(
            "forward_swap_rate",
            [](const model::G2pp& g, double expiry, double tenor, int freq) {
                return g.forward_swap_rate(model::SwaptionSpec::regular(expiry, tenor, 0.0, true, freq));
            },
            py::arg("expiry"), py::arg("tenor"), py::arg("fixed_freq") = 1);

    m.def("bachelier_price", &model::bachelier_price, py::arg("F"), py::arg("K"), py::arg("T"), py::arg("sigma"),
          py::arg("annuity") = 1.0, py::arg("is_call") = true);
    m.def("bachelier_implied_vol", &model::bachelier_implied_vol, py::arg("price"), py::arg("F"), py::arg("K"),
          py::arg("T"), py::arg("annuity") = 1.0, py::arg("is_call") = true);

    // ---- calibration -------------------------------------------------------------------------
    // quotes: list of dicts {expiry, tenor, normal_vol_bp}. Returns a dict.
    m.def(
        "calibrate_g2pp",
        [](const curve::DiscountCurve& c, const py::list& quotes, int fixed_freq, const std::vector<double>& weights,
           double rho_max) {
            std::vector<market::SwaptionVolQuote> q;
            for (const auto& item : quotes) {
                const auto d = item.cast<py::dict>();
                q.push_back({d["expiry"].cast<double>(), d["tenor"].cast<double>(), d["normal_vol_bp"].cast<double>()});
            }
            calib::CalibrationOptions opt;
            opt.fixed_freq = fixed_freq;
            opt.weights = weights;
            opt.bounds.rho_max = rho_max;
            const auto r = calib::calibrate_g2pp(c, q, opt);
            py::dict out;
            out["params"] = r.params;
            out["a"] = r.params.a;
            out["b"] = r.params.b;
            out["sigma"] = r.params.sigma;
            out["eta"] = r.params.eta;
            out["rho"] = r.params.rho;
            out["rmse_bp"] = r.rmse_bp;
            out["weighted_rmse_bp"] = r.weighted_rmse_bp;
            out["errors_bp"] = r.errors_bp;
            out["model_vols_bp"] = r.model_vols_bp;
            out["market_vols_bp"] = r.market_vols_bp;
            out["iterations"] = r.iterations;
            out["total_iterations"] = r.total_iterations;
            out["converged"] = r.converged;
            out["status"] = std::string(calib::to_string(r.status));
            out["gradient_measure"] = r.gradient_measure;
            out["at_bound"] = r.at_bound;
            out["best_start"] = r.best_start;
            return out;
        },
        py::arg("curve"), py::arg("quotes"), py::arg("fixed_freq") = 1,
        py::arg("weights") = std::vector<double>{}, py::arg("rho_max") = 0.999);

    // ---- simulation (diagnostics only: returns nested lists [date][path]) ---------------------
    m.def(
        "simulate_g2pp",
        [](const model::G2pp& g, const std::vector<double>& grid, std::size_t n_paths, std::uint64_t seed,
           bool sobol, bool antithetic) {
            if (n_paths * grid.size() > 5'000'000)
                throw std::invalid_argument("simulate_g2pp (Python): at most 5e6 path-dates for diagnostics.");
            const sim::G2ppSimulator simr(g, grid);
            sim::SimConfig cfg;
            cfg.n_paths = n_paths;
            cfg.seed = seed;
            cfg.rng = sobol ? sim::RngKind::Sobol : sim::RngKind::Pseudo;
            cfg.antithetic = antithetic;
            const auto sc = simr.simulate(cfg);
            std::vector<std::vector<double>> x(sc.n_dates()), y(sc.n_dates()), d(sc.n_dates());
            for (std::size_t k = 0; k < sc.n_dates(); ++k) {
                x[k].assign(sc.x_row(k), sc.x_row(k) + n_paths);
                y[k].assign(sc.y_row(k), sc.y_row(k) + n_paths);
                d[k].resize(n_paths);
                for (std::size_t p = 0; p < n_paths; ++p) d[k][p] = sc.disc_at(k, p);
            }
            py::dict out;
            out["grid"] = sc.grid;
            out["x"] = x;
            out["y"] = y;
            out["discount"] = d;
            return out;
        },
        py::arg("model"), py::arg("grid"), py::arg("n_paths") = 1000, py::arg("seed") = 42, py::arg("sobol") = false,
        py::arg("antithetic") = false);

    // ---- portfolio MtM (summary only: the cube itself is never returned) -----------------------
    // trades: list of dicts. Common keys: type ("swap" | "swaption"), trade_id, netting_set,
    // notional, maturity. Swap: fixed_rate; optional payer (True: pay fixed), start (0), fixed_freq (1),
    // float_freq (4), float_spread (0). Swaption (underlying starts at expiry): strike, expiry;
    // optional payer (True), long (True), fixed_freq (1), float_freq (4). Unknown keys are rejected.
    // fixings: optional list of dicts {trade_id, reset, rate} for seasoned swaps.
    // Simulates n_paths paths of the model on the default grid (portfolio_grid), prices the cube and
    // returns {netting_set_id: {"times", "mean_mtm", "mean_discounted_mtm"}} over the exposure dates:
    // mean of V(t) and of D(0,t) V(t) over the paths.
    // Shared by portfolio_exposure and portfolio_exposure_report: parse the dicts, simulate, price the cube.
    struct PortfolioRun {
        exposure::Portfolio pf;
        sim::SimGrid grid;
        sim::ScenarioSet sc;
        exposure::MtmCube cube;
    };
    const auto run_portfolio = [](const model::G2pp& g, const py::list& trades, std::size_t n_paths, std::uint64_t seed,
                                  const py::list& fixings, sim::RngKind rng, bool antithetic, std::size_t replicates) {
        {
            auto name_of = [](std::size_t i) { return "trades[" + std::to_string(i) + "]"; };
            auto want = [&](const py::dict& d, const char* key, std::size_t i) -> py::object {
                if (!d.contains(key)) throw std::invalid_argument(name_of(i) + ": missing field '" + key + "'.");
                return d[key];
            };
            auto get_num = [&](const py::dict& d, const char* key, std::size_t i) {
                try {
                    return want(d, key, i).cast<double>();
                } catch (const py::cast_error&) {
                    throw std::invalid_argument(name_of(i) + ": field '" + key + "' must be a number.");
                }
            };
            auto opt_num = [&](const py::dict& d, const char* key, std::size_t i, double dflt) {
                return d.contains(key) ? get_num(d, key, i) : dflt;
            };
            auto opt_int = [&](const py::dict& d, const char* key, std::size_t i, int dflt) {
                if (!d.contains(key)) return dflt;
                const double v = get_num(d, key, i);
                if (v != std::floor(v) || std::abs(v) > 1e6)
                    throw std::invalid_argument(name_of(i) + ": field '" + key + "' must be an integer.");
                return static_cast<int>(v);
            };
            auto opt_bool = [&](const py::dict& d, const char* key, std::size_t i, bool dflt) {
                if (!d.contains(key)) return dflt;
                try {
                    return d[key].cast<bool>();
                } catch (const py::cast_error&) {
                    throw std::invalid_argument(name_of(i) + ": field '" + key + "' must be a bool.");
                }
            };
            auto get_str = [&](const py::dict& d, const char* key, std::size_t i) {
                try {
                    return want(d, key, i).cast<std::string>();
                } catch (const py::cast_error&) {
                    throw std::invalid_argument(name_of(i) + ": field '" + key + "' must be a string.");
                }
            };
            auto check_keys = [&](const py::dict& d, std::size_t i, const std::vector<std::string>& allowed) {
                for (const auto& kv : d) {
                    const std::string k = py::str(kv.first);
                    if (std::find(allowed.begin(), allowed.end(), k) == allowed.end())
                        throw std::invalid_argument(name_of(i) + ": unknown field '" + k + "'.");
                }
            };

            exposure::Portfolio pf;
            std::vector<std::string> set_order;
            std::size_t idx = 0;
            for (const auto& item : trades) {
                if (!py::isinstance<py::dict>(item)) throw std::invalid_argument(name_of(idx) + " must be a dict.");
                const auto d = item.cast<py::dict>();
                const std::string type = get_str(d, "type", idx);
                const std::string ns = get_str(d, "netting_set", idx);
                if (std::find(set_order.begin(), set_order.end(), ns) == set_order.end()) {
                    pf.add_netting_set({ns, ns});
                    set_order.push_back(ns);
                }
                trade::SwapSpec sp;
                sp.trade_id = get_str(d, "trade_id", idx);
                sp.netting_set_id = ns;
                sp.notional = get_num(d, "notional", idx);
                sp.maturity = get_num(d, "maturity", idx);
                sp.payer_fixed = opt_bool(d, "payer", idx, true);
                sp.fixed_freq = opt_int(d, "fixed_freq", idx, 1);
                sp.float_freq = opt_int(d, "float_freq", idx, 4);
                if (type == "swap") {
                    check_keys(d, idx, {"type", "trade_id", "netting_set", "notional", "maturity", "fixed_rate", "payer", "start",
                                        "fixed_freq", "float_freq", "float_spread"});
                    sp.fixed_rate = get_num(d, "fixed_rate", idx);
                    sp.start = opt_num(d, "start", idx, 0.0);
                    sp.float_spread = opt_num(d, "float_spread", idx, 0.0);
                    pf.add_trade(std::make_shared<trade::InterestRateSwap>(sp));
                } else if (type == "swaption") {
                    check_keys(d, idx, {"type", "trade_id", "netting_set", "notional", "maturity", "strike", "expiry", "payer",
                                        "long", "fixed_freq", "float_freq"});
                    const double expiry = get_num(d, "expiry", idx);
                    sp.fixed_rate = get_num(d, "strike", idx);
                    sp.start = expiry;
                    pf.add_trade(std::make_shared<trade::EuropeanSwaption>(
                        sp.trade_id, ns, trade::InterestRateSwap(sp), expiry, opt_bool(d, "long", idx, true)));
                } else {
                    throw std::invalid_argument(name_of(idx) + ": type must be 'swap' or 'swaption', got '" + type + "'.");
                }
                ++idx;
            }
            if (pf.trades().empty()) throw std::invalid_argument("portfolio_exposure: no trades.");
            if (n_paths == 0) throw std::invalid_argument("portfolio_exposure: n_paths must be > 0.");

            trade::FixingHistory hist;
            std::size_t fi = 0;
            for (const auto& item : fixings) {
                const std::string who = "fixings[" + std::to_string(fi) + "]";
                if (!py::isinstance<py::dict>(item)) throw std::invalid_argument(who + " must be a dict.");
                const auto d = item.cast<py::dict>();
                for (const char* key : {"trade_id", "reset", "rate"})
                    if (!d.contains(key)) throw std::invalid_argument(who + ": missing field '" + key + "'.");
                try {
                    hist.add(d["trade_id"].cast<std::string>(), d["reset"].cast<double>(), d["rate"].cast<double>());
                } catch (const py::cast_error&) {
                    throw std::invalid_argument(who + ": wrong field type.");
                }
                ++fi;
            }

            const auto grid = exposure::portfolio_grid(pf);
            if (static_cast<double>(n_paths) * static_cast<double>(grid.n_exposure()) *
                    static_cast<double>(pf.netting_sets().size()) > 5e7)
                throw std::invalid_argument("portfolio_exposure (Python): at most 5e7 cube cells.");
            sim::SimConfig cfg;
            cfg.n_paths = n_paths;
            cfg.seed = seed;
            cfg.rng = rng;
            cfg.antithetic = antithetic;
            cfg.rqmc_replicates = replicates;
            PortfolioRun run;
            run.sc = sim::G2ppSimulator(g, grid.times).simulate(cfg);
            run.cube = exposure::compute_mtm_cube(pf, g, run.sc, grid, hist);
            run.grid = grid;
            run.pf = std::move(pf);
            return run;
        }
    };

    m.def(
        "portfolio_exposure",
        [run_portfolio](const model::G2pp& g, const py::list& trades, std::size_t n_paths, std::uint64_t seed,
                        const py::list& fixings) {
            const auto run = run_portfolio(g, trades, n_paths, seed, fixings, sim::RngKind::Pseudo, false, 1);
            const auto& cube = run.cube;
            const auto& sc = run.sc;
            const auto& pf = run.pf;
            py::dict out;
            for (std::size_t s = 0; s < cube.n_sets; ++s) {
                std::vector<double> mean(cube.n_dates), mean_disc(cube.n_dates);
                for (std::size_t dd = 0; dd < cube.n_dates; ++dd) {
                    const auto row = cube.set_row(s, dd);
                    double a = 0.0, b = 0.0;
                    for (std::size_t p = 0; p < cube.n_paths; ++p) {
                        a += row[p];
                        b += sc.disc_at(cube.grid_index[dd], p) * row[p];
                    }
                    mean[dd] = a / static_cast<double>(cube.n_paths);
                    mean_disc[dd] = b / static_cast<double>(cube.n_paths);
                }
                py::dict r;
                r["times"] = cube.dates;
                r["mean_mtm"] = mean;
                r["mean_discounted_mtm"] = mean_disc;
                out[py::str(pf.netting_sets()[s].id)] = r;
            }
            return out;
        },
        py::arg("model"), py::arg("trades"), py::arg("n_paths") = 5000, py::arg("seed") = 42,
        py::arg("fixings") = py::list());

    // ---- Phase 3: exposure profiles and regulatory metrics (summaries only, never the cube) ----------
    // Same trades / fixings format as portfolio_exposure. rng: "pseudo" or "sobol"; antithetic pairs
    // (n_paths even); replicates > 1 (sobol only, n_paths % replicates == 0) gives batch-means standard
    // errors, a single Sobol sequence has none (the s.e. lists hold NaN, se_available False).
    // Returns {netting_set_id: {...}} with, over the exposure dates "times": ee, ene, dee, dene, mtm and
    // their *_se, eff_ee, quantiles (the PFE levels), pfe / pfe_lo / pfe_hi (one list per level), the
    // sampling info (n_paths, rng, antithetic, n_replicates, se_available) and "regulatory":
    // {maturity, horizon, alpha, epe, eepe, ead, peak_pfe (per level), peak_pfe_date (per level)}.
    // Definitions: see include/ccr/exposure/profiles.hpp.
    m.def(
        "portfolio_exposure_report",
        [run_portfolio](const model::G2pp& g, const py::list& trades, std::size_t n_paths, std::uint64_t seed,
                        const py::list& fixings, const std::string& rng, bool antithetic, std::size_t replicates,
                        const std::vector<double>& quantiles, double alpha, double horizon_cap) {
            sim::RngKind kind;
            if (rng == "pseudo")
                kind = sim::RngKind::Pseudo;
            else if (rng == "sobol")
                kind = sim::RngKind::Sobol;
            else
                throw std::invalid_argument("portfolio_exposure_report: rng must be 'pseudo' or 'sobol'.");
            const auto run = run_portfolio(g, trades, n_paths, seed, fixings, kind, antithetic, replicates);
            exposure::ReportOptions opts;
            opts.profiles.quantiles = quantiles;
            opts.regulatory.alpha = alpha;
            opts.regulatory.horizon_cap = horizon_cap;
            const auto reports = exposure::make_exposure_reports(run.pf, run.cube, run.sc, opts);
            py::dict out;
            for (const auto& rep : reports) {
                const auto& p = rep.profiles;
                const auto& reg = rep.regulatory;
                py::dict r;
                r["times"] = p.dates;
                r["ee"] = p.ee;
                r["ene"] = p.ene;
                r["dee"] = p.dee;
                r["dene"] = p.dene;
                r["mtm"] = p.mtm;
                r["ee_se"] = p.ee_se;
                r["ene_se"] = p.ene_se;
                r["dee_se"] = p.dee_se;
                r["dene_se"] = p.dene_se;
                r["mtm_se"] = p.mtm_se;
                r["eff_ee"] = reg.eff_ee;
                r["quantiles"] = p.quantiles;
                r["pfe"] = p.pfe;
                r["pfe_lo"] = p.pfe_lo;
                r["pfe_hi"] = p.pfe_hi;
                r["n_paths"] = p.n_paths;
                r["rng"] = rng;
                r["antithetic"] = p.sampling.antithetic;
                r["n_replicates"] = p.sampling.n_replicates;
                r["se_available"] = p.se_available;
                py::dict rg;
                rg["maturity"] = reg.maturity;
                rg["horizon"] = reg.horizon;
                rg["alpha"] = reg.alpha;
                rg["epe"] = reg.epe;
                rg["eepe"] = reg.eepe;
                rg["ead"] = reg.ead;
                rg["peak_pfe"] = reg.peak_pfe;
                rg["peak_pfe_date"] = reg.peak_pfe_date;
                r["regulatory"] = rg;
                out[py::str(rep.netting_set_id)] = r;
            }
            return out;
        },
        py::arg("model"), py::arg("trades"), py::arg("n_paths") = 5000, py::arg("seed") = 42,
        py::arg("fixings") = py::list(), py::arg("rng") = "pseudo", py::arg("antithetic") = false,
        py::arg("replicates") = 1, py::arg("quantiles") = std::vector<double>{0.95, 0.99}, py::arg("alpha") = 1.4,
        py::arg("horizon_cap") = 1.0);
}
