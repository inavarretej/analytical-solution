# Krafla RSS fits, all models with one procedure (rss_fit_common.jl), 2026-11-10.
# Joint fit of the Foulger et al. (1992) 1987-1990 and Hofton & Foulger (1996) 1987-1992
# profiles, t0 = 1975, T = b/V with V = 18 mm/yr (NUVEL-1A), Hofton offset c solved
# analytically at every (p, b). Models: EV RSS (a), diffusion RSS (kappa), EVE RSS (a, with
# tau_R = H/(a(1 - nu)); fast quadrature of maxwell_fastq.jl, checked in
# src/checks/eve_fastq_check.jl). Floor: T >= 33 yr, i.e. b >= V * 33 yr: no rifting episode
# followed the 1975-1984 Krafla Fires through at least 2008, the end of the InSAR record that
# Ali et al. (2014) explain with relaxation, plate spreading and magma chambers alone (same kind
# of floor as Asal, no new intrusion 1978-2016). It also keeps tau < T for the RSS forms.
# Writes reports/krafla_rss_fits.csv, reports/krafla_rss_fits_report.txt,
#        reports/krafla_rss_grids.jls (global and fine chi^2 grids, for the figures).
# Run with:  julia -t auto --project=. src/figures/krafla_rss_fits.jl
using CSV, DataFrames, Printf, Dates
include("../models/viscous.jl")
include("../models/maxwell.jl")
include("../models/maxwell_fastq.jl")
include("../parameters.jl")          # H, nu_L
include("rss_fit_common.jl")
mkpath("reports")
println("Julia threads: $(Threads.nthreads())")

yr = 3600.0 * 24 * 365
V  = 0.018 / yr
T0 = 1975
foulger = CSV.read("data/extracted_data.csv", DataFrame)
hofton  = CSV.read("data/hofton.csv", DataFrame)
xf, uf, sf = foulger.X .* 1e3, foulger.Y ./ 100, foulger.SD ./ 100
xh, uh, sh = hofton.X  .* 1e3, hofton.Y  ./ 100, hofton.SD  ./ 100
tf = ((1987 - T0) * yr, (1990 - T0) * yr)
th = ((1987 - T0) * yr, (1992 - T0) * yr)
N   = length(xf) + length(xh)
dof = N - 3                                   # p, b, c
T_floor = (2008 - T0) * yr                    # T >= 33 yr
b_min = V * T_floor
wh = 1 ./ sh .^ 2

ell = H / (1 - nu_L)
Qf, Qh = EVEFastQ(xf, ell), EVEFastQ(xh, ell)

models = [
    (name = "EV RSS", pname = "a (m/s)",
     pred = (p, b) -> (diff_css(xf, tf..., b, V, p), diff_css(xh, th..., b, V, p)), p_lims = (1e-7, 1e-2)),
    (name = "Diffusion RSS", pname = "kappa (m^2/s)",
     pred = (p, b) -> (diff_foulger_rss(xf, tf..., b, p, V), diff_foulger_rss(xh, th..., b, p, V)), p_lims = (1e-2, 1e2)),
    (name = "EVE RSS", pname = "a (m/s)",
     pred = (p, b) -> (eve_rss_du(Qf, tf..., p, b, V), eve_rss_du(Qh, th..., p, b, V)), p_lims = (1e-7, 1e-2)),
]

function chi2_parts(pred, p, b)
    pf, ph = pred(p, b)
    c  = sum(wh .* (uh .- ph)) / sum(wh)
    cf = sum(((uf .- pf) ./ sf) .^ 2)
    ch = sum(((uh .- ph .- c) ./ sh) .^ 2)
    (cf + ch, c, cf, ch)
end
chi2_fun(pred) = (p, b) -> b < b_min ? NaN : chi2_parts(pred, p, b)[1]

# RMSE (unweighted, divided by the number of points) of the residuals at the best fit, in cm:
# F92, HF96 (offset c applied) and both profiles together (same quantity, same units).
rms(r) = sqrt(sum(abs2, r) / length(r))
function rmse_parts(pred, p, b)
    pf, ph = pred(p, b)
    c  = sum(wh .* (uh .- ph)) / sum(wh)
    rf, rh = uf .- pf, uh .- ph .- c
    100 .* (rms(rf), rms(rh), rms(vcat(rf, rh)))
end

results = [merge(fit_model(m.name, chi2_fun(m.pred), m.p_lims, (b_min, 20.0), dof),
                 (pname = m.pname, parts = nothing)) for m in models]
results = [merge(r, (parts = chi2_parts(m.pred, r.p, r.b), rmse = rmse_parts(m.pred, r.p, r.b))) for (r, m) in zip(results, models)]

# ── Outputs ──────────────────────────────────────────────────────────────────
serialize("reports/krafla_rss_grids.jls", Dict(r.name => (global_grid = r.global_grid, fine_grid = r.fine_grid,
          p = r.p, b = r.b, chi2 = r.chi2) for r in results))
c_ev = results[1].chi2
Tyr(b) = b / V / yr
tR(a) = ell / a / yr
rows = map(results) do r
    (model = r.name, param = r.pname, p = r.p, b = r.b, T_yr = Tyr(r.b),
     tauR_yr = startswith(r.name, "EVE") ? tR(r.p) : NaN, c_cm = 100 * r.parts[2],
     chi2 = r.chi2, chi2_F92 = r.parts[3], chi2_HF96 = r.parts[4], chi2_r = r.chi2r, dAIC = r.chi2 - c_ev,
     rmse_cm = r.rmse[3], rmse_F92_cm = r.rmse[1], rmse_HF96_cm = r.rmse[2],
     p_lo_raw = r.raw.p[1], p_hi_raw = r.raw.p[2], b_lo_raw = r.raw.b[1], b_hi_raw = r.raw.b[2],
     p_lo_scaled = r.scaled.p[1], p_hi_scaled = r.scaled.p[2], b_lo_scaled = r.scaled.b[1], b_hi_scaled = r.scaled.b[2])
end
CSV.write("reports/krafla_rss_fits.csv", DataFrame(rows))

open("reports/krafla_rss_fits_report.txt", "w") do io
    println(io, "Krafla RSS fits (krafla_rss_fits.jl), generated $(now())")
    println(io, "Joint F92 + HF96, t0 = 1975, V = 18 mm/yr, T = b/V >= 33 yr (no episode 1975-2008), c solved analytically; N = $N, k = 3, dof = $dof.")
    println(io, "Global grid 201 x 201, log-spaced: a in [1e-7, 1e-2] m/s, kappa in [1e-2, 1e2] m^2/s, b in [$(round(b_min, digits = 3)), 20] m.")
    println(io, "1-sigma: projection of Delta chi2 <= 2.30 (raw errors) and <= 2.30 chi2_r (errors scaled by sqrt(chi2_r)).\n")
    for (r, w) in zip(results, rows)
        @printf(io, "%s\n  %s = %.4e   b = %.4f m   T = %.1f yr", r.name, r.pname, r.p, r.b, w.T_yr)
        isnan(w.tauR_yr) || @printf(io, "   tau_R = %.2f yr", w.tauR_yr)
        @printf(io, "   c = %.2f cm\n  chi2 = %.3f (F92 %.2f, HF96 %.2f)   chi2_r = %.3f   dAIC vs EV = %+.2f\n",
                w.c_cm, r.chi2, w.chi2_F92, w.chi2_HF96, r.chi2r, w.dAIC)
        @printf(io, "  RMSE = %.3f cm (F92 %.3f cm, HF96 %.3f cm)\n", w.rmse_cm, w.rmse_F92_cm, w.rmse_HF96_cm)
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
print(read("reports/krafla_rss_fits_report.txt", String))
