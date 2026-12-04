using CairoMakie, CSV, DataFrames, Printf, Optim, Dates, ColorSchemes, LaTeXStrings

# Krafla: EV RSS, paper EVE RSS and alternative EVE RSS (best fits read from
# reports/krafla_v_constrained_combined_params.csv and
# reports/krafla_eve_alt_params.csv, not refit) against the Foulger diffusion
# model in RSS (diff_foulger_rss, vault note "Foulger diffusion model in
# recurrent steady state (RSS) - full derivation"), fitted here under the same
# conditions: same data, t0 = 1975, V = 1.8 cm/yr, T = b/V, one (kappa, b)
# shared by both profiles, Hofton offset c solved analytically (k = 3). The
# single-dike diffusion fit is refit too, for reference. Comparison only: no
# existing script, figure or report is modified.
#   fig/fig_krafla_foulger_rss_compare.png
#   reports/krafla_foulger_rss_report.txt, reports/krafla_foulger_rss_params.csv
mkpath("fig"); mkpath("reports")

include("../models/viscous.jl")
include("../models/maxwell.jl")
include("../models/maxwell_alt.jl")
include("../parameters.jl")   # H, E_L, nu_L
sci(x) = @sprintf("%.2e", x)

yr    = 3600.0 * 24 * 365     # same year length as krafla_v_constrained_combined.jl
V_lit = 0.018 / yr
T0    = 1975
tau_R_from_a(a) = H / (a * (1 - nu_L))

foulger = CSV.read("data/extracted_data.csv", DataFrame)
hofton  = CSV.read("data/hofton.csv", DataFrame)
xf, uf, sf = foulger.X .* 1e3, foulger.Y ./ 100, foulger.SD ./ 100
xh, uh, sh = hofton.X  .* 1e3, hofton.Y  ./ 100, hofton.SD  ./ 100
tf = ((1987 - T0) * yr, (1990 - T0) * yr)
th = ((1987 - T0) * yr, (1992 - T0) * yr)
N  = length(xf) + length(xh)

pred_ev(x, ti, tf_, a, b) = diff_css(x, ti, tf_, b, V_lit, a)
pred_eve(x, ti, tf_, a, b) = (tR = tau_R_from_a(a);
    get_u_css_maxwell_split.(x, tf_, b, V_lit, a, tR) .- get_u_css_maxwell_split.(x, ti, b, V_lit, a, tR))
pred_alt(x, ti, tf_, a, b) = (tR = tau_R_from_a(a);
    get_u_css_maxwell_alt.(x, tf_, b, V_lit, a, tR) .- get_u_css_maxwell_alt.(x, ti, b, V_lit, a, tR))
pred_dif1(x, ti, tf_, kappa, b) = diff_foulger(x, ti, tf_, b, kappa)
pred_difR(x, ti, tf_, kappa, b) = diff_foulger_rss(x, ti, tf_, b, kappa, V_lit)

const wh = 1 ./ sh .^ 2
function joint_chi2(pred, p1, p2)
    (p1 <= 0 || p2 <= 0) && return (1e12, 0.0, 1e12, 1e12)
    pf = pred(xf, tf..., p1, p2)
    ph = pred(xh, th..., p1, p2)
    c  = sum(wh .* (uh .- ph)) / sum(wh)
    cf = sum(((uf .- pf) ./ sf) .^ 2)
    ch = sum(((uh .- ph .- c) ./ sh) .^ 2)
    (cf + ch, c, cf, ch)
end

P1 = CSV.read("reports/krafla_v_constrained_combined_params.csv", DataFrame)
P2 = CSV.read("reports/krafla_eve_alt_params.csv", DataFrame)
row(P, m) = only(eachrow(filter(r -> r.model == m, P)))
ev, eve, alt = row(P1, "EV"), row(P1, "EVE"), row(P2, "EVE RSS (alternative)")

# ── Fit the two diffusion models: grid in (log kappa, b), then Nelder-Mead ──
const DCHI2 = [2.30, 6.17, 11.83]
function chi2_grid(pred, k_vec, b_vec)
    G = Matrix{Float64}(undef, length(k_vec), length(b_vec))
    Threads.@threads for j in eachindex(b_vec)
        for i in eachindex(k_vec)
            G[i, j] = joint_chi2(pred, k_vec[i], b_vec[j])[1]
        end
    end
    G
end
function fit_diffusion(pred, name)
    println("Fitting $name jointly to Foulger + Hofton …")
    k_c = 10 .^ range(-1.5, 1.5, length = 61); b_c = collect(range(0.2, 8.0, length = 79))
    Gc  = chi2_grid(pred, k_c, b_c); ic = argmin(Gc)
    (ic[1] in (1, length(k_c)) || ic[2] in (1, length(b_c))) &&
        @warn "$name: coarse-grid minimum on the grid edge" kappa = k_c[ic[1]] b = b_c[ic[2]]
    res = optimize(q -> joint_chi2(pred, 10^q[1], q[2])[1], [log10(k_c[ic[1]]), b_c[ic[2]]], NelderMead())
    kap, b = 10^Optim.minimizer(res)[1], Optim.minimizer(res)[2]
    @printf("  kappa = %.4f m^2/s, b = %.4f m, χ² = %.3f\n", kap, b, Optim.minimum(res))
    kap, b
end
kap1, b1 = fit_diffusion(pred_dif1, "Foulger diffusion, single dike")
kapR, bR = fit_diffusion(pred_difR, "Foulger diffusion, RSS")

# Landscape and 1σ ranges of the diffusion RSS
function zoomed_grid(pred, p0, b0; n_search = 31, n_final = 121, max_iter = 8)
    p_half, b_half = 0.2, 0.1 * b0
    grid(n) = (10 .^ range(log10(p0) - p_half, log10(p0) + p_half, length = n),
               collect(range(max(0.05, b0 - b_half), b0 + b_half, length = n)))
    for _ in 1:max_iter
        p_vec, b_vec = grid(n_search)
        G = chi2_grid(pred, p_vec, b_vec)
        m3 = G .≤ minimum(G) + DCHI2[3]
        (any(m3[1, :]) || any(m3[end, :]) || any(m3[:, 1]) || any(m3[:, end])) || break
        p_half *= 1.6; b_half *= 1.6
    end
    p_vec, b_vec = grid(n_final)
    (p_vec, b_vec, chi2_grid(pred, p_vec, b_vec))
end
println("Building diffusion-RSS landscape …")
k_vec, b_vec, G = zoomed_grid(pred_difR, kapR, bR)
cmin = min(minimum(G), joint_chi2(pred_difR, kapR, bR)[1])
in1  = G .≤ cmin + DCHI2[1]
k1 = extrema(k_vec[[i for i in axes(G, 1) if any(in1[i, :])]])
b1r = extrema(b_vec[[j for j in axes(G, 2) if any(in1[:, j])]])

models = [(name = "EV RSS",                     p = ev.a,  b = ev.b,  pred = pred_ev,   color = :purple,     style = :solid,   kind = :a),
          (name = "EVE RSS (paper)",            p = eve.a, b = eve.b, pred = pred_eve,  color = :navy,       style = :dash,    kind = :a),
          (name = "EVE RSS (alternative)",      p = alt.a, b = alt.b, pred = pred_alt,  color = :darkorange, style = :dash,    kind = :a),
          (name = "Diffusion RSS",              p = kapR,  b = bR,    pred = pred_difR, color = :red,        style = :solid,   kind = :kappa),
          (name = "Diffusion, single dike",     p = kap1,  b = b1,    pred = pred_dif1, color = :gray40,     style = :dashdot, kind = :kappa)]
stats = map(models) do m
    chi2, c, cf, ch = joint_chi2(m.pred, m.p, m.b)
    T = m.name == "Diffusion, single dike" ? NaN : m.b / V_lit
    tauR = startswith(m.name, "EVE") ? tau_R_from_a(m.p) : NaN
    (; m.name, m.kind, m.p, m.b, T, tauR, chi2, c, cf, ch)
end

# ── Report ───────────────────────────────────────────────────────────────────
k = 3; aic(c) = c + 2k
open("reports/krafla_foulger_rss_report.txt", "w") do io
    println(io, "Krafla — EV / EVE RSS against the Foulger diffusion model in RSS (V = 1.8 cm/yr, T = b/V, t0 = 1975, N = $N)")
    println(io, "Generated: $(Dates.now())")
    println(io, "EV, paper EVE and alternative EVE read from reports/krafla_v_constrained_combined_params.csv and")
    println(io, "reports/krafla_eve_alt_params.csv (not refit; χ² recomputed here). Both diffusion models fitted here.")
    println(io, "Free: (a or kappa), b; Hofton offset c solved analytically (k = 3 for every model). ΔAIC relative to EV RSS.\n")
    @printf(io, "  %-24s %14s %8s %7s %7s %7s %9s %9s %9s %7s %8s\n",
            "Model", "a (m/s) | κ (m²/s)", "b (m)", "T (yr)", "τR (yr)", "c (cm)", "χ²", "χ²_F92", "χ²_HF96", "χ²_r", "ΔAIC")
    for s in stats
        @printf(io, "  %-24s %14s %8.4f %7.1f %7.2f %7.2f %9.2f %9.2f %9.2f %7.3f %+8.2f\n",
                s.name, s.kind == :a ? @sprintf("%.3e", s.p) : @sprintf("κ = %.3f", s.p), s.b, s.T / yr, s.tauR / yr,
                100s.c, s.chi2, s.cf, s.ch, s.chi2 / (N - k), aic(s.chi2) - aic(stats[1].chi2))
    end
    @printf(io, "\n  Diffusion RSS 1σ (Δχ² ≤ 2.30 projections): κ ∈ [%.3f, %.3f] m²/s, b ∈ [%.3f, %.3f] m, T ∈ [%.1f, %.1f] yr\n",
            k1..., b1r..., (b1r ./ V_lit ./ yr)...)
    @printf(io, "  ΔAIC (diffusion RSS − diffusion single dike) = %+.2f\n", aic(stats[4].chi2) - aic(stats[5].chi2))
end
CSV.write("reports/krafla_foulger_rss_params.csv",
          DataFrame(model = [s.name for s in stats], a_or_kappa = [s.p for s in stats], b = [s.b for s in stats],
                    c_hofton = [s.c for s in stats], T_yr = [s.T / yr for s in stats],
                    tau_R_yr = [s.tauR / yr for s in stats], chi2 = [s.chi2 for s in stats],
                    chi2_F92 = [s.cf for s in stats], chi2_HF96 = [s.ch for s in stats]))
print(read("reports/krafla_foulger_rss_report.txt", String))

# ── Figure ───────────────────────────────────────────────────────────────────
fig = Figure(size = (2600, 2000), fontsize = 36)
x_km = range(-180, 180, length = 721); x_m = collect(x_km .* 1e3)
panels = [(fig[1, 1], "Foulger et al. (1992), τ = 12–15 yr", xf, uf, sf, tf, false),
          (fig[1, 2], "Hofton & Foulger (1996), τ = 12–17 yr", xh, uh, sh, th, true)]
axs = map(panels) do (pos, title, xo, uo, so, tt, offset)
    ax = Axis(pos, title = title, xlabel = "Distance from Krafla volcanic system (km)",
              ylabel = "Displacement (cm)", limits = (-180, 180, -15, 22))
    for (m, s) in zip(models, stats)
        lines!(ax, x_km, (m.pred(x_m, tt..., m.p, m.b) .+ (offset ? s.c : 0.0)) .* 100,
               color = m.color, linestyle = m.style, linewidth = 4,
               label = @sprintf("%s  (χ² = %.1f)", m.name, s.chi2))
    end
    errorbars!(ax, xo ./ 1e3, uo .* 100, so .* 100, color = :black)
    scatter!(ax, xo ./ 1e3, uo .* 100, color = :black, markersize = 12)
    ax
end
axislegend(axs[1], position = :rb, labelsize = 26)

# (c) zoom near the axis, Hofton profile
ax_c = Axis(fig[2, 1], title = "Hofton & Foulger (1996), near the axis", xlabel = "Distance (km)",
            ylabel = "Displacement (cm)", limits = (-40, 40, -8, 22))
xz = collect(range(-40e3, 40e3, length = 801))
for (m, s) in zip(models, stats)
    lines!(ax_c, xz ./ 1e3, (m.pred(xz, th..., m.p, m.b) .+ s.c) .* 100, color = m.color, linestyle = m.style, linewidth = 4)
end
errorbars!(ax_c, xh ./ 1e3, uh .* 100, sh .* 100, color = :black)
scatter!(ax_c, xh ./ 1e3, uh .* 100, color = :black, markersize = 12)

# (d) diffusion-RSS landscape
ax_d = Axis(fig[2, 2], xscale = log10, xlabel = L"\kappa\ \ (\mathrm{m^2\,s^{-1}})", ylabel = L"b\ \ (\mathrm{m})",
            title = "Diffusion RSS, Δχ² (T = b/V)")
cmap = cgrad(ColorSchemes.bamako100, 20, categorical = true)
hm = heatmap!(ax_d, k_vec, b_vec, G .- cmin, colormap = cmap, colorrange = (0, DCHI2[3] * 1.4), highclip = cmap[end])
for (lev, c) in zip(DCHI2, [:white, :gold, :tomato])
    contour!(ax_d, k_vec, b_vec, G .- cmin, levels = [lev], color = c, linewidth = 3)
end
scatter!(ax_d, [kapR], [bR], color = :magenta, marker = :xcross, markersize = 26)
Colorbar(fig[2, 3], hm, label = L"\Delta\chi^2", ticks = ([0; DCHI2], ["0", "1σ", "2σ", "3σ"]))
for (ax, l) in zip((axs..., ax_c, ax_d), ("(a)", "(b)", "(c)", "(d)"))
    text!(ax, 0.02, 0.98, text = l, space = :relative, align = (:left, :top), fontsize = 44)
end
save("fig/fig_krafla_foulger_rss_compare.png", fig, px_per_unit = 2)
println("Saved fig/fig_krafla_foulger_rss_compare.png")
