using CairoMakie, CSV, DataFrames, Printf, Optim, QuasiMonteCarlo, Statistics, Random, LinearAlgebra

mkpath("fig"); mkpath("reports")
Random.seed!(20261109)

include("../models/viscous.jl")
sci(x) = @sprintf("%.2e", x)

# Hybrid EV fit to both Krafla datasets (Foulger et al. 1992, Hofton & Foulger 1996):
#
#   u = u_STEP(a, b1) + sum_{n>=1} u_STEP(t + nT; a, b2),   T = b2 / V
#
# b1: opening of the 1975-84 episode (t0 = 1975), modelled as one STEP.
# b2: opening of each earlier background dike, every T = b2/V (never fit).
# Phase: the last background dike came T before the episode, so the episode
# takes the place of the n = 0 term of the Heki sum. One shared a.
# The n >= 1 sum is RSS - STEP (closed form; src/checks/hybrid_rss_past_check.jl).
# b1 = b2 recovers the plain EV RSS, so the RSS is nested in this model.
#
# Constraint (user, 2026-11-09): past dikes differ from the episode by at most
# a fraction maxdiff (10% or 50%), (1 - maxdiff) b1 <= b2 <= (1 + maxdiff) b1.
# Fitted parameters: a, b1, r = b2/b1 in [r_lo, r_hi], plus the Hofton offset
# c (solved analytically).
# The unconstrained fit (r free) is reported for reference only; its optimum
# is the b2 -> 0 limit, continuous opening at V that stops at t0, where the
# n >= 1 sum tends to v = (V/pi) arctan(x/(a t)).

yr  = 3600.0 * 24 * 365
V   = 0.018 / yr        # m/s, full rate NUVEL-1A (DeMets et al. 1994); far field V/2 per flank
T0  = 1975
# Allowed |b2 - b1| / b1, set with HYBRID_MAXDIFF (default 0.10; e.g. 0.5 for
# 50%; "free" for no constraint, b2/b1 in [1e-4, 100])
maxdiff_env = get(ENV, "HYBRID_MAXDIFF", "0.10")
free = maxdiff_env == "free"
maxdiff = free ? Inf : parse(Float64, maxdiff_env)
r_lo, r_hi = free ? (1e-4, 100.0) : (1 - maxdiff, 1 + maxdiff)   # allowed b2/b1
tag = free ? "_free" : "_$(round(Int, 100maxdiff))pct"
constraint_txt = free ? "no constraint on b2/b1" : "|b2 − b1| ≤ $(round(Int, 100maxdiff))% b1"

# ── Data ─────────────────────────────────────────────────────────────────────
foulger = CSV.read("data/extracted_data.csv", DataFrame)
hofton  = CSV.read("data/hofton.csv", DataFrame)
xf, uf, sf = foulger.X .* 1e3, foulger.Y ./ 100, foulger.SD ./ 100
xh, uh, sh = hofton.X .* 1e3,  hofton.Y ./ 100,  hofton.SD ./ 100
tif, tff = (1987 - T0) * yr, (1990 - T0) * yr
tih, tfh = (1987 - T0) * yr, (1992 - T0) * yr
N_total  = length(xf) + length(xh)

const wh = 1 ./ sh .^ 2
best_c(ph) = sum(wh .* (uh .- ph)) / sum(wh)
chi2w(p, o, s) = sum(((o .- p) ./ s) .^ 2)

# Joint chi2 of pred(x, ti, tf, p) with the Hofton offset at its optimum.
function joint(pred, p)
    pf = pred(xf, tif, tff, p); ph = pred(xh, tih, tfh, p)
    c  = best_c(ph)
    chi2w(pf, uf, sf) + chi2w(ph .+ c, uh, sh), c
end

pred_hybrid(x, ti, tf, p) = diff_hybrid(x, ti, tf, p[2], p[2] * p[3], V, p[1])   # p = (a, b1, r = b2/b1)
pred_rss(x, ti, tf, p)    = diff_css(x, ti, tf, p[2], V, p[1])                    # p = (a, b)
pred_step(x, ti, tf, p)   = diff_step(x, ti, tf, p[2], p[1])                      # p = (a, b)

# Continuous-background limit b2 -> 0: v_bkg = (V/pi) arctan(x/(a t)), and its
# integral between the two epochs (antiderivative checked against quadrature).
dcont(x, ti, tf, a) = (V / pi) * (tf * atan(x / (a * tf)) - ti * atan(x / (a * ti)) +
                                  (x / (2a)) * log((x^2 + (a * tf)^2) / (x^2 + (a * ti)^2)))
pred_cont(x, ti, tf, p) = diff_step(x, ti, tf, p[2], p[1]) .+ dcont.(x, ti, tf, p[1])   # p = (a, b1)

# LHS (log-uniform) over the box, Nelder-Mead in log-parameters from the best
# n_top samples; reports how many refinements agree with the best.
function fit(pred, lb, ub; n = 20000, n_top = 8, tol = 1e-4)
    f(q) = any(q .< log10.(lb)) || any(q .> log10.(ub)) ? 1e12 : joint(pred, 10 .^ q)[1]
    plan = QuasiMonteCarlo.sample(n, log10.(lb), log10.(ub), LatinHypercubeSample())
    samps = [plan[:, i] for i in 1:n]
    order = sortperm([f(s) for s in samps])
    res = [optimize(f, samps[i], NelderMead(), Optim.Options(g_tol = 1e-12, iterations = 20000)) for i in order[1:n_top]]
    sort!(res, by = Optim.minimum)
    best = optimize(f, Optim.minimizer(res[1]), NelderMead(), Optim.Options(g_tol = 1e-14, iterations = 20000))
    chis = Optim.minimum.(res)
    n_ok = count(c -> abs(c - Optim.minimum(best)) < tol * Optim.minimum(best) + 1e-6, chis)
    @printf("    refinements chi2 = %s  (%d/%d agree)\n", string(round.(chis, digits = 3)), n_ok, n_top)
    p = 10 .^ Optim.minimizer(best)
    p, joint(pred, p)...
end

println("Hybrid EV fit, $constraint_txt (a, b1, r; T = b2/V, V = 18 mm/yr, t0 = $T0) …")
p_h, chi2_h, c_h = fit(pred_hybrid, [1e-8, 1e-3, r_lo], [1e-2, 30.0, r_hi])
a_h, b1_h, r_h = p_h
b2_h = r_h * b1_h
T_h  = b2_h / V

println("Plain EV RSS fit (a, b; T = b/V) …")
p_r, chi2_r, c_r = fit(pred_rss, [1e-8, 1e-3], [1e-2, 30.0]; n = 8000, n_top = 5)
println("Unconstrained hybrid, reference (r free) …")
p_u, chi2_u, c_u = fit(pred_hybrid, [1e-8, 1e-3, 1e-4], [1e-2, 30.0, 100.0]; n = 20000, n_top = 8)
println("Continuous-background limit (a, b1), reference …")
p_c, chi2_c, c_c = fit(pred_cont, [1e-8, 1e-3], [1e-2, 30.0]; n = 8000, n_top = 5)
println("STEP-only fit (a, b; no background) …")
p_s, chi2_s, c_s = fit(pred_step, [1e-8, 1e-3], [1e-2, 30.0]; n = 8000, n_top = 5)

# ── Profile chi2 along r = b2/b1 (min over a, b1) ────────────────────────────
r_grid = 10 .^ range(log10(free ? 0.01 : 0.2), log10(2.0), length = 81)
prof = Float64[]; prof_p = Vector{Float64}[]
for r in r_grid
    g(q) = joint(pred_hybrid, [10^q[1], 10^q[2], r])[1]
    starts = [[log10(a_h), log10(b1_h)], [log10(p_r[1]), log10(p_r[2])]]
    rs = [optimize(g, s, NelderMead(), Optim.Options(g_tol = 1e-12, iterations = 5000)) for s in starts]
    best = rs[argmin(Optim.minimum.(rs))]
    push!(prof, Optim.minimum(best)); push!(prof_p, 10 .^ Optim.minimizer(best))
end
r_on_edge = r_h < r_lo * 1.001 || r_h > r_hi * 0.999
at_cont   = chi2_h - chi2_c < 1e-2   # free fit indistinguishable from the b2 -> 0 limit

# ── 1-sigma from the Hessian of the profile chi2 (c profiled), q = (log10 a, b1) ──
# r is reported separately: at an edge of [0.9, 1.1] the Hessian in r is not meaningful.
function hessian(f, q0, h)
    n = length(q0); H = zeros(n, n)
    for i in 1:n, j in i:n
        ei = zeros(n); ej = zeros(n); ei[i] = h[i]; ej[j] = h[j]
        H[i, j] = H[j, i] = (f(q0 + ei + ej) - f(q0 + ei - ej) - f(q0 - ei + ej) + f(q0 - ei - ej)) / (4h[i] * h[j])
    end
    H
end
fq(q) = joint(pred_hybrid, [10^q[1], q[2], r_h])[1]
Cov = 2 * inv(hessian(fq, [log10(a_h), b1_h], [1e-3, 1e-3 * b1_h]))
sd  = sqrt.(abs.(diag(Cov))); rho = Cov[1, 2] / (sd[1] * sd[2])

# ── Report ───────────────────────────────────────────────────────────────────
aic(chi2, k) = chi2 + 2k          # k incl. Hofton offset c
k_h, k_r, k_u, k_s = 4, 3, 4, 3
io = IOBuffer()
@printf(io, "Krafla hybrid EV fit (N = %d, V = 18 mm/yr full rate, t0 = %d)\n", N_total, T0)
@printf(io, "model: u = STEP(a, b1) + sum_{n>=1} STEP(t + nT; a, b2), T = b2/V, %s\n\n", constraint_txt)
@printf(io, "HYBRID   a = %s m/s  b1 = %.3f m  b2 = %.3f m (b2/b1 = %.3f)  T = %.1f yr  c = %.4f m  chi2 = %.2f  chi2/nu = %.3f (nu = %d)\n",
        sci(a_h), b1_h, b2_h, r_h, T_h / yr, c_h, chi2_h, chi2_h / (N_total - k_h), N_total - k_h)
r_on_edge && @printf(io, "         b2/b1 on the edge of the allowed range [%.1f, %.1f]\n", r_lo, r_hi)
free && at_cont && @printf(io, "         optimum = b2 -> 0 limit (continuous opening at V that stops at t0); b2, T not resolved\n")
@printf(io, "         1-sigma at fixed b2/b1 (Hessian, c profiled): log10 a ± %.3f, b1 ± %.3f m, r(a,b1) = %+.2f\n", sd..., rho)
@printf(io, "EV RSS   a = %s m/s  b = %.3f m  T = %.1f yr  c = %.4f m  chi2 = %.2f  chi2/nu = %.3f\n",
        sci(p_r[1]), p_r[2], p_r[2] / V / yr, c_r, chi2_r, chi2_r / (N_total - k_r))
@printf(io, "STEP     a = %s m/s  b = %.3f m  c = %.4f m  chi2 = %.2f  chi2/nu = %.3f\n",
        sci(p_s[1]), p_s[2], c_s, chi2_s, chi2_s / (N_total - k_s))
@printf(io, "reference, b2/b1 free: a = %s m/s  b1 = %.3f m  b2 = %.3f m  chi2 = %.2f   (b2 -> 0 limit: b1 = %.3f m, chi2 = %.2f)\n",
        sci(p_u[1]), p_u[2], p_u[2] * p_u[3], chi2_u, p_c[2], chi2_c)
@printf(io, "\nAIC: hybrid %.2f | EV RSS %.2f (dAIC = %+.2f) | STEP %.2f (dAIC = %+.2f) | hybrid r free %.2f (dAIC = %+.2f)\n",
        aic(chi2_h, k_h), aic(chi2_r, k_r), aic(chi2_r, k_r) - aic(chi2_h, k_h),
        aic(chi2_s, k_s), aic(chi2_s, k_s) - aic(chi2_h, k_h), aic(chi2_u, k_u), aic(chi2_u, k_u) - aic(chi2_h, k_h))
@printf(io, "nesting check: chi2_hybrid <= chi2_RSS ? %s\n", chi2_h <= chi2_r + 1e-6)
@printf(io, "\nprofile chi2(b2/b1), min over (a, b1):\n")
for (r, c2, p) in zip(r_grid, prof, prof_p)
    @printf(io, "  b2/b1 = %.3f  chi2 = %8.3f  a = %s  b1 = %.3f  b2 = %.3f  T = %6.1f yr%s\n",
            r, c2, sci(p[1]), p[2], r * p[2], r * p[2] / V / yr, r_lo <= r <= r_hi ? "  *" : "")
end
report = String(take!(io)); print(report)
write("reports/krafla_hybrid_report$(tag).txt", report)
CSV.write("reports/krafla_hybrid_params$(tag).csv", DataFrame(
    model = ["hybrid$(tag)", "EV_RSS", "STEP", "hybrid_free"], a = [a_h, p_r[1], p_s[1], p_u[1]],
    b1 = [b1_h, NaN, p_s[2], p_u[2]], b2 = [b2_h, p_r[2], NaN, p_u[2] * p_u[3]], c_hofton = [c_h, c_r, c_s, c_u],
    chi2 = [chi2_h, chi2_r, chi2_s, chi2_u], k = [k_h, k_r, k_s, k_u]))
println("reports/krafla_hybrid_report$(tag).txt, reports/krafla_hybrid_params$(tag).csv saved")

# ── Figure ───────────────────────────────────────────────────────────────────
xkm = range(-180, 180, length = 1501); xm = collect(xkm) .* 1e3
fig = Figure(size = (2600, 1700), fontsize = 36)

function panel!(pos, title, xo, uo, so, ti, tf, c_hyb, c_rss)
    ax = Axis(pos, title = title, xlabel = "Distance from Krafla volcanic system (km)",
              ylabel = "Displacement (cm)", limits = (-180, 180, -15, 20))
    stp = diff_step(xm, ti, tf, b1_h, a_h)
    bkg = diff_css_past(xm, ti, tf, b2_h, V, a_h)
    lines!(ax, xkm, (pred_rss(xm, ti, tf, p_r) .+ c_rss) .* 100, color = :gray55, linewidth = 3,
           label = "EV RSS | a=$(sci(p_r[1])) m/s  b=$(round(p_r[2], digits = 2)) m")
    lines!(ax, xkm, stp .* 100, color = :darkorange, linewidth = 2.5, linestyle = :dash,
           label = "STEP part (b1=$(round(b1_h, digits = 2)) m)")
    lines!(ax, xkm, (bkg .+ c_hyb) .* 100, color = :teal, linewidth = 2.5, linestyle = :dash,
           label = "past dikes, n≥1 (b2=$(round(b2_h, digits = 2)) m, T=$(round(Int, T_h / yr)) yr)" * (c_hyb == 0 ? "" : " + c"))
    lines!(ax, xkm, (stp .+ bkg .+ c_hyb) .* 100, color = :purple, linewidth = 4,
           label = "Hybrid | a=$(sci(a_h)) m/s")
    errorbars!(ax, xo ./ 1e3, uo .* 100, so .* 100, color = :black)
    scatter!(ax, xo ./ 1e3, uo .* 100, color = :black, markersize = 12)
    axislegend(ax, position = :rb, labelsize = 22)
    ax
end

panel!(fig[1, 1], "Foulger et al. (1992), 1987–1990", xf, uf, sf, tif, tff, 0.0, 0.0)
panel!(fig[1, 2], "Hofton & Foulger (1996), 1987–1992", xh, uh, sh, tih, tfh, c_h, c_r)

axp = Axis(fig[2, 1:2], xscale = log10, xlabel = "b2 / b1", ylabel = "χ² (min over a, b1)",
           title = free ? "Profile χ² along b2/b1 (no constraint)" :
                          "Profile χ² along b2/b1 (shaded: allowed, $constraint_txt)",
           xticks = free ? [0.01, 0.03, 0.1, 0.3, 0.5, 1.0, 2.0] : [0.2, 0.3, 0.5, 0.7, 0.9, 1.0, 1.1, 1.5, 2.0])
free || vspan!(axp, r_lo, r_hi, color = (:purple, 0.12))
free && hlines!(axp, [chi2_c], color = :purple, linestyle = :dot, linewidth = 2)
free && text!(axp, r_grid[1], chi2_c, text = "b2 → 0 limit (continuous opening)", align = (:left, :bottom), fontsize = 26, color = :purple)
lines!(axp, r_grid, prof, color = :purple, linewidth = 3)
hlines!(axp, [chi2_r], color = :gray55, linestyle = :dash, linewidth = 2)
scatter!(axp, [r_h], [chi2_h], color = :purple, markersize = 20)
text!(axp, r_grid[end], chi2_r, text = "EV RSS χ² (b2 = b1)", align = (:right, :bottom), fontsize = 26, color = :gray40)

save("fig/fig_krafla_hybrid_fit$(tag).png", fig, px_per_unit = 2)
println("fig/fig_krafla_hybrid_fit$(tag).png saved")
