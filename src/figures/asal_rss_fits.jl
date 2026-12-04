# Asal RSS fits, all models with one procedure (rss_fit_common.jl), 2026-11-10.
# Joint fit of the EP00-DF00 time series and the rift-perpendicular velocity profile (data,
# predictions and conventions of asal_v_constrained_common.jl): T = b/V with V = 13 mm/yr,
# profile in the Somalia frame (shift V/2), floor T >= 37.2 yr (no new intrusion 1978-2016).
# Models: EV RSS (a), diffusion RSS (kappa), EVE RSS (a, tau_R = H/(a(1 - nu)), adaptive
# split forms of maxwell.jl).
# Writes reports/asal_rss_fits.csv, reports/asal_rss_fits_report.txt,
#        reports/asal_rss_grids.jls (global and fine chi^2 grids, for the figures).
# Run with:  julia -t auto --project=. src/figures/asal_rss_fits.jl
using Dates
include("asal_v_constrained_common.jl")   # data, pred_*_ev, pred_*_eve, joint_chi2_raw, T floor
include("rss_fit_common.jl")
mkpath("reports")
println("Julia threads: $(Threads.nthreads())")

V     = V_cases[1].V
dof   = N_total - 2                        # p, b
b_min = V * T_min_no_repeat

# pred_ts_dif / pred_prof_dif: asal_v_constrained_common.jl

models = [
    (name = "EV RSS",        pname = "a (m/s)",       ts = pred_ts_ev,  pr = pred_prof_ev,  p_lims = (1e-7, 1e-2)),
    (name = "Diffusion RSS", pname = "kappa (m^2/s)", ts = pred_ts_dif, pr = pred_prof_dif, p_lims = (1e-4, 1e2)),
    (name = "EVE RSS",       pname = "a (m/s)",       ts = pred_ts_eve, pr = pred_prof_eve, p_lims = (1e-7, 1e-2)),
]

chi2_parts(m, p, b) = (weighted_chi2(tref(t -> m.ts(t, p, b, V), obs_t), obs_dL, obs_sig),
                       weighted_chi2(m.pr(prof_x_m, p, b, V), prof_v, prof_sig))
chi2_fun(m) = (p, b) -> b < b_min ? NaN : sum(chi2_parts(m, p, b))

# RMSE (unweighted, divided by the number of points) of the residuals at the best fit, per data
# set because the units differ: time series in mm, profile in mm/yr.
rms(r) = sqrt(sum(abs2, r) / length(r))
rmse_parts(m, p, b) = (rms(obs_dL .- tref(t -> m.ts(t, p, b, V), obs_t)),
                       rms(prof_v .- m.pr(prof_x_m, p, b, V)))

results = [merge(fit_model(m.name, chi2_fun(m), m.p_lims, (b_min, 20.0), dof), (pname = m.pname,)) for m in models]
parts   = [chi2_parts(m, r.p, r.b) for (m, r) in zip(models, results)]
rmses   = [rmse_parts(m, r.p, r.b) for (m, r) in zip(models, results)]

# ── Outputs ──────────────────────────────────────────────────────────────────
serialize("reports/asal_rss_grids.jls", Dict(r.name => (global_grid = r.global_grid, fine_grid = r.fine_grid,
          p = r.p, b = r.b, chi2 = r.chi2) for r in results))
c_ev = results[1].chi2
Tyr(b) = b / V / yr
tR(a) = tau_R_from_a(a) / yr
rows = map(zip(results, parts, rmses)) do (r, pc, rm)
    (model = r.name, param = r.pname, p = r.p, b = r.b, T_yr = Tyr(r.b),
     tauR_yr = startswith(r.name, "EVE") ? tR(r.p) : NaN,
     chi2 = r.chi2, chi2_ts = pc[1], chi2_prof = pc[2], chi2_r = r.chi2r, dAIC = r.chi2 - c_ev,
     rmse_ts_mm = rm[1], rmse_prof_mm_yr = rm[2],
     p_lo_raw = r.raw.p[1], p_hi_raw = r.raw.p[2], b_lo_raw = r.raw.b[1], b_hi_raw = r.raw.b[2],
     p_lo_scaled = r.scaled.p[1], p_hi_scaled = r.scaled.p[2], b_lo_scaled = r.scaled.b[1], b_hi_scaled = r.scaled.b[2])
end
CSV.write("reports/asal_rss_fits.csv", DataFrame(rows))

open("reports/asal_rss_fits_report.txt", "w") do io
    println(io, "Asal RSS fits (asal_rss_fits.jl), generated $(now())")
    println(io, "Time series (N = $N_ts) + profile (N = $N_prof), V = 13 mm/yr, T = b/V >= 37.2 yr; N = $N_total, k = 2, dof = $dof.")
    println(io, "Global grid 201 x 201, log-spaced: a in [1e-7, 1e-2] m/s, kappa in [1e-4, 1e2] m^2/s, b in [$(round(b_min, digits = 3)), 20] m.")
    println(io, "1-sigma: projection of Delta chi2 <= 2.30 (raw errors) and <= 2.30 chi2_r (errors scaled by sqrt(chi2_r)).\n")
    for (r, w) in zip(results, rows)
        @printf(io, "%s\n  %s = %.4e   b = %.4f m   T = %.1f yr", r.name, r.pname, r.p, r.b, w.T_yr)
        isnan(w.tauR_yr) || @printf(io, "   tau_R = %.2f yr", w.tauR_yr)
        @printf(io, "\n  chi2 = %.3f (ts %.2f, chi2/N %.3f; profile %.2f, chi2/N %.3f)   chi2_r = %.3f   dAIC vs EV = %+.2f\n",
                r.chi2, w.chi2_ts, w.chi2_ts / N_ts, w.chi2_prof, w.chi2_prof / N_prof, r.chi2r, w.dAIC)
        @printf(io, "  RMSE: time series %.3f mm, profile %.3f mm/yr\n", w.rmse_ts_mm, w.rmse_prof_mm_yr)
        for (lab, s) in (("raw   ", r.raw), ("scaled", r.scaled))
            @printf(io, "  1-sigma %s: p in [%.4e, %.4e]   b in [%.4f, %.4f] m   T in [%.1f, %.1f] yr%s\n", lab,
                    s.p..., s.b..., Tyr(s.b[1]), Tyr(s.b[2]), s.at_edge ? "   (reaches grid edge)" : "")
        end
        @printf(io, "  global-grid interior local minima (Delta chi2 < 100): %d", length(r.local_minima))
        for (i, j, d) in r.local_minima[1:min(end, 3)]
            @printf(io, "; p = %.2e, b = %.2f, dchi2 = %.1f", r.global_grid.p[i], r.global_grid.b[j], d)
        end
        println(io, "\n")
    end
end
print(read("reports/asal_rss_fits_report.txt", String))
