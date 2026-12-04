using CairoMakie, CSV, DataFrames, Printf, Optim, ColorSchemes, LaTeXStrings, Dates

include("asal_v_constrained_common.jl")   # data, V cases, predictions, joint_chi2

# Wide search of the Asal EVE RSS parameter space. Exploratory, not a paper figure, and it does not
# touch reports/asal_css_v_constrained_params.csv: the paper fit stays as it is.
#
# Question: why does the EV minimum not show up in the EVE (a, b) landscape?
# With the shared modulus, tau_R = H/(a(1-nu)), so ell_M = a tau_R = H/(1-nu) is FIXED by H:
#     alpha(k) = a k / (1 + ell_M k),     EV is the limit ell_M k << 1, i.e. H -> 0 at fixed a.
# At H = 10 km, ell_M = 13.3 km exceeds every distance in the Asal data, so EV is not inside the
# (a, b) plane at any a. It is reached along a third axis, H. Three searches:
#   A. (a, b) at H = 10 km, far wider than the fit bounds: is there any other minimum?
#   B. (a, H) with b minimised at every point: how does the EV minimum connect to the EVE one?
#   C. min over (a, b) at each H, tracked from the EV end up to H = 50 km; then a free (a, b, H) fit.
# T = b/V and V_pl = V/2 at every point, T >= T_min as in the fits.
mkpath("fig")
mkpath("reports")
println("Julia threads: $(Threads.nthreads())")

V = V_cases[1].V
b_floor = V * T_min_no_repeat
b_max   = 20.0                     # T = 1540 yr
ell(Hx) = Hx / (1 - nu_L)

pts_H(t, a, b, V, tR) = 2 .* get_u_css_maxwell_split.(x0_m, mod.(t, b / V), b, V, a, tR) .* 1000
ppr_H(x, a, b, V, tR) = get_v_css_maxwell_split.(x_rel(x), mod(t_epoch_profile, b / V), b, V, a, tR) .* 1000 .* yr .+ V * yr * 1000 / 2
function chi2_H(a, b, Hx)
    tR = Hx / (a * (1 - nu_L))
    joint_chi2_raw((t, a, b, V) -> pts_H(t, a, b, V, tR), (x, a, b, V) -> ppr_H(x, a, b, V, tR), a, b, V)
end
chi2_ev(a, b) = joint_chi2_raw(pred_ts_ev, pred_prof_ev, a, b, V)

params = CSV.read(params_csv, DataFrame)
best(model) = only(eachrow(filter(r -> r.model == model, params)))
a_ev, b_ev, c_ev    = best("EV").a, best("EV").b, best("EV").chi2
a_eve, b_eve, c_eve = best("EVE").a, best("EVE").b, best("EVE").chi2

# Strict local minima of a grid, 8-neighbour, ignoring the edges and the masked region
function local_minima(G)
    out = CartesianIndex{2}[]
    for I in CartesianIndices((2:size(G, 1) - 1, 2:size(G, 2) - 1))
        c = G[I]
        isfinite(c) || continue
        all(c < G[I + CartesianIndex(di, dj)] for di in -1:1, dj in -1:1 if (di, dj) != (0, 0)) && push!(out, I)
    end
    out
end

# Nelder-Mead in (log10 a, log10 b) from each grid minimum; the bounds act as a penalty
function polish(f, a0, b0)
    g(q) = begin
        a, b = 10^q[1], 10^q[2]
        (b < b_floor || b > b_max) ? 1e12 : f(a, b)
    end
    r = optimize(g, [log10(a0), log10(b0)], NelderMead(), Optim.Options(iterations = 2000))
    10^Optim.minimizer(r)[1], 10^Optim.minimizer(r)[2], Optim.minimum(r)
end
function unique_minima(f, a_vec, b_vec, G)
    sols = [polish(f, a_vec[I[1]], b_vec[I[2]]) for I in local_minima(G)]
    sort!(sols, by = s -> s[3])
    out = NTuple{3,Float64}[]
    for s in sols
        any(o -> abs(log10(o[1] / s[1])) < 0.01 && abs(log10(o[2] / s[2])) < 0.01, out) || push!(out, s)
    end
    out
end

# ── A. Wide (a, b) at H = 10 km, and the same window for EV ──────────────────
a_vec = 10 .^ range(-8, -1, length = 361)
b_vec = 10 .^ range(log10(b_floor), log10(b_max), length = 241)
function grid_ab(f)
    G = fill(Inf, length(a_vec), length(b_vec))
    Threads.@threads for i in eachindex(a_vec)
        for j in eachindex(b_vec)
            G[i, j] = f(a_vec[i], b_vec[j])
        end
    end
    G
end
println("A. wide (a, b) grids …")
t_A = @elapsed begin
    G_eve = grid_ab((a, b) -> chi2_H(a, b, H))
    G_ev  = grid_ab(chi2_ev)
end
min_eve = unique_minima((a, b) -> chi2_H(a, b, H), a_vec, b_vec, G_eve)
min_ev  = unique_minima(chi2_ev, a_vec, b_vec, G_ev)
@printf("  done [%.0f s]; %d EVE and %d EV local minima\n", t_A, length(min_eve), length(min_ev))

# ── B. (a, H) with b minimised at every point ────────────────────────────────
a_B = 10 .^ range(-6.5, -2.5, length = 121)
H_B = 10 .^ range(0, log10(5e4), length = 101)     # 1 m to 50 km
b_scan = 10 .^ range(log10(b_floor), log10(b_max), length = 25)
function best_b(a, Hx)
    vals = [chi2_H(a, b, Hx) for b in b_scan]
    i = argmin(vals)
    lo, hi = b_scan[max(i - 1, 1)], b_scan[min(i + 1, end)]
    r = optimize(q -> chi2_H(a, 10^q, Hx), log10(lo), log10(hi), Brent(); abs_tol = 1e-4)
    Optim.minimum(r), 10^Optim.minimizer(r)
end
println("B. (a, H) grid, b minimised …")
G_B = fill(Inf, length(a_B), length(H_B)); B_B = similar(G_B)
t_B = @elapsed Threads.@threads for j in eachindex(H_B)
    for i in eachindex(a_B)
        G_B[i, j], B_B[i, j] = best_b(a_B[i], H_B[j])
    end
end
min_B = [(a_B[I[1]], H_B[I[2]], G_B[I], B_B[I]) for I in local_minima(G_B)]
@printf("  done [%.0f s]; %d grid local minima\n", t_B, length(min_B))

# ── C. Branch of minima along H, followed by continuation from the EV end ────
# Continuation from H -> 0 follows the branch that contains EV. Going down from H = 10 km checks
# that the paper's EVE minimum lies on that same branch.
H_C = 10 .^ range(0, log10(5e4), length = 57)
function follow(Hs, a0, b0)
    out = NTuple{4,Float64}[]
    a, b = a0, b0
    for Hx in Hs
        a, b, c = polish((aa, bb) -> chi2_H(aa, bb, Hx), a, b)
        push!(out, (Hx, a, b, c))
    end
    out
end
println("C. branch along H …")
up   = follow(H_C, a_ev, b_ev)
down = sort(follow(reverse(H_C), a_eve, b_eve), by = r -> r[1])
agree = maximum(abs(u[4] - d[4]) for (u, d) in zip(up, down))
@printf("  up/down continuation: max |Δχ²| = %.3f\n", agree)

# Free (a, b, H) fit from several starts along the branch
function fit3(q0)
    g(q) = begin
        a, b, Hx = 10^q[1], 10^q[2], 10^q[3]
        (b < b_floor || b > b_max || Hx < 1.0 || Hx > 1e6) ? 1e12 : chi2_H(a, b, Hx)
    end
    r = optimize(g, q0, NelderMead(), Optim.Options(iterations = 4000))
    (a = 10^Optim.minimizer(r)[1], b = 10^Optim.minimizer(r)[2], H = 10^Optim.minimizer(r)[3], chi2 = Optim.minimum(r))
end
starts = [[log10(u[2]), log10(u[3]), log10(u[1])] for u in up[1:8:end]]
fits3  = sort([fit3(q) for q in starts], by = f -> f.chi2)
f3 = fits3[1]

# Scaling for where the EV minimum lands: at x0 << ell_M, alpha ~ 1/tau_R, and the baseline (x0 = 2 km)
# needs the same time scale as in EV, x0/a_ev. So tau_R ~ x0/a_ev, i.e. a ~ a_ev ell_M/x0.
a_scale(Hx) = a_ev * ell(Hx) / x0_m

# ── Numerical check of the split forms at the points quoted ─────────────────
function check_split(a, b, Hx)
    tR = Hx / (a * (1 - nu_L))
    t  = (obs_t[5], obs_t[end])
    du = maximum(abs(2 * get_u_css_maxwell_split(x0_m, mod(s, b / V), b, V, a, tR) -
                     2 * get_u_css_maxwell_closed(x0_m, mod(s, b / V), b, V, a, tR; k_limit_scale = 100.0)) for s in t) * 1000
    dv = maximum(abs(get_v_css_maxwell_split(x_rel(x), mod(t_epoch_profile, b / V), b, V, a, tR) -
                     get_v_css_maxwell_closed(x_rel(x), mod(t_epoch_profile, b / V), b, V, a, tR; k_limit_scale = 100.0)) for x in prof_x_m[[2, 8, 14]]) * 1000 * yr
    du, dv
end

# ── Report ───────────────────────────────────────────────────────────────────
open("reports/asal_eve_wide_landscape.txt", "w") do io
    println(io, "Asal: wide search of the EVE RSS parameter space (T = b/V, V = 13 mm/yr, N = $N_total)")
    println(io, "Generated: $(Dates.now())")
    println(io, "Exploratory. The paper fit in $params_csv is not changed.\n")
    @printf(io, "Paper fits: EV a = %.3e, b = %.4f, χ² = %.3f | EVE (H = 10 km) a = %.3e, b = %.4f, χ² = %.3f\n\n", a_ev, b_ev, c_ev, a_eve, b_eve, c_eve)

    @printf(io, "A. (a, b) at H = 10 km, a in [1e-8, 1e-1] m/s, b in [%.3f, %.0f] m (%d x %d)\n", b_floor, b_max, length(a_vec), length(b_vec))
    println(io, "  EVE local minima (polished): a (m/s), b (m), T (yr), τ_R (yr), χ²")
    for s in min_eve
        @printf(io, "    %.3e  %7.3f  %7.1f  %8.2f  %10.3f\n", s[1], s[2], s[2] / V / yr, tau_R_from_a(s[1]) / yr, s[3])
    end
    println(io, "  EV local minima (polished): a (m/s), b (m), T (yr), χ²")
    for s in min_ev
        @printf(io, "    %.3e  %7.3f  %7.1f  %10.3f\n", s[1], s[2], s[2] / V / yr, s[3])
    end
    @printf(io, "  EVE at H = 10 km evaluated at the EV (a, b): χ² = %.1f, τ_R = %.1f yr\n\n", chi2_H(a_ev, b_ev, H), tau_R_from_a(a_ev) / yr)

    @printf(io, "B. (a, H), b minimised, a in [%.1e, %.1e], H in [1 m, 50 km]: grid local minima\n", extrema(a_B)...)
    for m in min_B
        @printf(io, "    a = %.3e  H = %.0f m  b = %.3f  χ² = %.3f\n", m...)
    end
    println(io)

    println(io, "C. Branch of minima along H (continuation from the EV end)")
    println(io, "  H (m)    ell_M (km)   a (m/s)      a_ev ell_M/x0   b (m)    T (yr)   τ_R (yr)    χ²      χ² − χ²_EV")
    for u in up[1:4:end]
        @printf(io, "  %8.0f  %8.3f  %.3e  %.3e  %7.3f  %6.1f  %9.3f  %9.3f  %+9.3f\n", u[1], ell(u[1]) / 1e3, u[2], a_scale(u[1]), u[3],
                u[3] / V / yr, u[1] / (u[2] * (1 - nu_L)) / yr, u[4], u[4] - c_ev)
    end
    @printf(io, "  Continuation down from the paper's EVE minimum gives the same branch: max |Δχ²| = %.3f\n\n", agree)

    println(io, "Free (a, b, H) fit, k = 3 (multi-start): a, b, H, τ_R, χ²")
    for f in fits3
        @printf(io, "    %.3e  %.4f  %10.1f m  %8.3f yr  %.3f\n", f.a, f.b, f.H, f.H / (f.a * (1 - nu_L)) / yr, f.chi2)
    end
    @printf(io, "  ΔAIC against EV (k = 2): %+.2f\n\n", f3.chi2 + 2 * 3 - (c_ev + 2 * 2))

    println(io, "Split form against the closed form at k_limit_scale = 100: |Δ(2u)| (mm), |Δv| (mm/yr)")
    for (lab, a, b, Hx) in (("paper EVE", a_eve, b_eve, H), ("near EV, H = 10 m", up[9][2], up[9][3], up[9][1]), ("best free H", f3.a, f3.b, f3.H))
        @printf(io, "    %-20s H = %10.1f m:  %.2e  %.2e\n", lab, Hx, check_split(a, b, Hx)...)
    end
end
println("reports/asal_eve_wide_landscape.txt  saved")

# ── Figure ───────────────────────────────────────────────────────────────────
cmap = cgrad(ColorSchemes.bamako100, 24, categorical = true)
fig = Figure(size = (2000, 1500), fontsize = 28)
crange = (log10(c_ev) - 0.05, 4.5)
function panel!(pos, x, y, Z, title, xl, yl)
    ax = Axis(pos, xscale = log10, yscale = log10, xlabel = xl, ylabel = yl, title = title)
    hm = heatmap!(ax, x, y, log10.(Z), colormap = cmap, colorrange = crange, highclip = cmap[end])
    contour!(ax, x, y, log10.(Z), levels = log10.([500.0, 1000.0, 3000.0]), color = :white, linewidth = 1.5)
    ax, hm
end
xl_a, yl_b, yl_H = L"a\ \ (\mathrm{m\,s^{-1}})", L"b\ \ (\mathrm{m})", L"H\ \ (\mathrm{m})"

ax1, hm = panel!(fig[1, 1], a_vec, b_vec, G_eve, "(a) EVE RSS, H = 10 km", xl_a, yl_b)
scatter!(ax1, [s[1] for s in min_eve], [s[2] for s in min_eve], color = :cyan, marker = :star5, markersize = 24, strokecolor = :black, strokewidth = 1, label = "EVE local minima")
scatter!(ax1, [a_ev], [b_ev], color = :magenta, marker = :xcross, markersize = 20, strokecolor = :black, strokewidth = 1, label = "EV best fit")
axislegend(ax1, position = :rt, labelsize = 22)

ax2, _ = panel!(fig[1, 2], a_vec, b_vec, G_ev, "(b) EV RSS, same window", xl_a, yl_b)
scatter!(ax2, [s[1] for s in min_ev], [s[2] for s in min_ev], color = :magenta, marker = :xcross, markersize = 20, strokecolor = :black, strokewidth = 1)

ax3, _ = panel!(fig[2, 1], a_B, H_B, G_B, "(c) EVE RSS, b minimised at every point", xl_a, yl_H)
lines!(ax3, [u[2] for u in up], [u[1] for u in up], color = :cyan, linewidth = 3, label = "branch of minima")
lines!(ax3, a_scale.(H_C[H_C .> 5e3]), H_C[H_C .> 5e3], color = :white, linestyle = :dash, linewidth = 2.5, label = L"a = a_{EV}\,\ell_M/x_0")
hlines!(ax3, [H], color = :black, linestyle = :dot, linewidth = 2, label = "H = 10 km (paper)")
scatter!(ax3, [a_eve], [H], color = :cyan, marker = :star5, markersize = 24, strokecolor = :black, strokewidth = 1, label = "paper EVE")
scatter!(ax3, [a_ev], [H_B[1] * 1.15], color = :magenta, marker = :xcross, markersize = 20, strokecolor = :black, strokewidth = 1, label = "EV limit")
axislegend(ax3, position = :lt, labelsize = 22)

ax4 = Axis(fig[2, 2], xscale = log10, xlabel = yl_H, ylabel = L"\min_{a,b}\ \chi^2", title = "(d) Best χ² along H")
lines!(ax4, [u[1] for u in up], [u[4] for u in up], color = :black, linewidth = 3, label = "EVE RSS, branch of minima")
hlines!(ax4, [c_ev], color = :magenta, linestyle = :dash, linewidth = 2.5, label = "EV RSS")
vlines!(ax4, [H], color = :black, linestyle = :dot, linewidth = 2, label = "H = 10 km (paper)")
scatter!(ax4, [H], [c_eve], color = :cyan, marker = :star5, markersize = 24, strokecolor = :black, strokewidth = 1)
axislegend(ax4, position = :lt, labelsize = 22)

Colorbar(fig[1:2, 3], hm, label = L"\log_{10}\chi^2", )
save("fig/fig_asal_eve_wide_landscape.png", fig, px_per_unit = 1.5)
println("fig/fig_asal_eve_wide_landscape.png  saved")
