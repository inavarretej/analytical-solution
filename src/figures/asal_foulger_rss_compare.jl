using CairoMakie, CSV, DataFrames, Printf, Optim, Dates, ColorSchemes, LaTeXStrings

# Asal: EV RSS, paper EVE RSS and alternative EVE RSS (best fits read from
# reports/asal_css_v_constrained_params.csv and reports/asal_eve_alt_params.csv,
# not refit) against the Foulger diffusion model in RSS (diff_foulger_rss,
# get_v_foulger_rss; vault note "Foulger diffusion model in recurrent steady
# state (RSS) - full derivation"), fitted here with the same data, T = b/V,
# V_pl = V/2 frame shift and T floor as asal_css_v_constrained.jl (k = 2 for
# every model). The single-dike diffusion model is not fitted: it has no
# far-field velocity, so it cannot match the Somalia-frame profile.
# Comparison only: no existing script, figure or report is modified.
#   fig/fig_asal_foulger_rss_compare.png
#   reports/asal_foulger_rss_report.txt, reports/asal_foulger_rss_params.csv
mkpath("fig"); mkpath("reports")

include("asal_v_constrained_common.jl")   # data, predictions, joint_chi2_raw (unchanged)
include("../models/maxwell_alt.jl")

V = V_cases[1].V

pred_ts_alt(t, a, b, V; k_limit_scale = nothing) =
    2 .* get_u_css_maxwell_alt.(x0_m, mod.(t, b / V), b, V, a, tau_R_from_a(a)) .* 1000
pred_prof_alt(x, a, b, V; k_limit_scale = nothing) =
    get_v_css_maxwell_alt.(x_rel(x), mod(t_epoch_profile, b / V), b, V, a, tau_R_from_a(a)) .* 1000 .* yr .+
    V * yr * 1000 / 2

# Diffusion RSS, same conventions as pred_ts_ev / pred_prof_ev: displacement
# accumulated since the last intrusion, velocity shifted by V/2 into the
# Somalia frame. The first argument is kappa (m^2/s) in place of a.
pred_ts_dif(t, kappa, b, V) = 2 .* diff_foulger_rss_scalar.(x0_m, 0.0, mod.(t, b / V), b, kappa, V) .* 1000
pred_prof_dif(x, kappa, b, V) =
    get_v_foulger_rss.(x_rel(x), mod(t_epoch_profile, b / V), kappa, b, V) .* 1000 .* yr .+ V * yr * 1000 / 2

chi2_dif(kappa, b) = (kappa <= 0 || b / V < T_min_no_repeat) ? 1e12 :
    joint_chi2_raw(pred_ts_dif, pred_prof_dif, kappa, b, V)

P1 = CSV.read(params_csv, DataFrame)
P2 = CSV.read("reports/asal_eve_alt_params.csv", DataFrame)
row(P, m) = only(eachrow(filter(r -> r.model == m, P)))
ev, eve, alt = row(P1, "EV"), row(P1, "EVE"), row(P2, "EVE RSS (alternative)")

# ── Fit the diffusion RSS: coarse grid in (log kappa, b), then Nelder-Mead ──
const DCHI2 = [2.30, 6.17, 11.83]
function chi2_grid(k_vec, b_vec)
    G = Matrix{Float64}(undef, length(k_vec), length(b_vec))
    Threads.@threads for j in eachindex(b_vec)
        for i in eachindex(k_vec)
            G[i, j] = b_vec[j] / V < T_min_no_repeat ? NaN : chi2_dif(k_vec[i], b_vec[j])
        end
    end
    G
end
println("Fitting diffusion RSS (T = b/V) to Asal time series + profile …")
b_floor = V * T_min_no_repeat
k_c = 10 .^ range(-2.0, 2.0, length = 81); b_c = collect(range(b_floor, 6.0, length = 111))
Gc  = chi2_grid(k_c, b_c); ic = argmin(replace(Gc, NaN => Inf))
(ic[1] in (1, length(k_c)) || ic[2] == length(b_c)) &&
    @warn "coarse-grid minimum on the grid edge" kappa = k_c[ic[1]] b = b_c[ic[2]]
res = optimize(q -> chi2_dif(10^q[1], q[2]), [log10(k_c[ic[1]]), b_c[ic[2]]], NelderMead())
kapR, bR = 10^Optim.minimizer(res)[1], Optim.minimizer(res)[2]
@printf("  kappa = %.4f m^2/s, b = %.4f m, T = %.1f yr, χ² = %.3f (b floor %.3f m)\n",
        kapR, bR, bR / V / yr, Optim.minimum(res), b_floor)

function zoomed_grid(k0, b0; n_search = 31, n_final = 121, max_iter = 8)
    k_half, b_half = 0.1, 0.05 * b0
    grid(n) = (10 .^ range(log10(k0) - k_half, log10(k0) + k_half, length = n),
               collect(range(b0 - b_half, b0 + b_half, length = n)))
    for _ in 1:max_iter
        k_vec, b_vec = grid(n_search)
        G = chi2_grid(k_vec, b_vec)
        m3 = replace(G, NaN => Inf) .≤ minimum(filter(!isnan, G)) + DCHI2[3]
        (any(m3[1, :]) || any(m3[end, :]) || any(m3[:, 1]) || any(m3[:, end])) || break
        k_half *= 1.6; b_half *= 1.6
    end
    k_vec, b_vec = grid(n_final)
    (k_vec, b_vec, chi2_grid(k_vec, b_vec))
end
println("Building diffusion-RSS landscape …")
k_vec, b_vec, G = zoomed_grid(kapR, bR)
cmin = min(minimum(filter(!isnan, G)), chi2_dif(kapR, bR))
in1  = replace(G, NaN => Inf) .≤ cmin + DCHI2[1]
k1 = extrema(k_vec[[i for i in axes(G, 1) if any(in1[i, :])]])
b1 = extrema(b_vec[[j for j in axes(G, 2) if any(in1[:, j])]])

models = [(name = "EV RSS",                p = ev.a,  b = ev.b,  ts = pred_ts_ev,  pr = pred_prof_ev,  color = :purple,     style = :solid, kind = :a),
          (name = "EVE RSS (paper)",       p = eve.a, b = eve.b, ts = pred_ts_eve, pr = pred_prof_eve, color = :navy,       style = :dash,  kind = :a),
          (name = "EVE RSS (alternative)", p = alt.a, b = alt.b, ts = pred_ts_alt, pr = pred_prof_alt, color = :darkorange, style = :dash,  kind = :a),
          (name = "Diffusion RSS",         p = kapR,  b = bR,    ts = pred_ts_dif, pr = pred_prof_dif, color = :red,        style = :solid, kind = :kappa)]

split_chi2(m) = (weighted_chi2(tref(t -> m.ts(t, m.p, m.b, V), obs_t), obs_dL, obs_sig),
                 weighted_chi2(m.pr(prof_x_m, m.p, m.b, V), prof_v, prof_sig))
stats = map(models) do m
    cts, cpr = split_chi2(m)
    (; m.name, m.kind, m.p, m.b, T = m.b / V, tauR = startswith(m.name, "EVE") ? tau_R_from_a(m.p) : NaN,
       chi2 = cts + cpr, chi2_ts = cts, chi2_prof = cpr)
end

# ── Report ───────────────────────────────────────────────────────────────────
k = 2; nu = N_total - k; aic(c) = c + 2k
open("reports/asal_foulger_rss_report.txt", "w") do io
    println(io, "Asal — EV / EVE RSS against the Foulger diffusion model in RSS (T = b/V, V = 13 mm/yr, N = $N_total)")
    println(io, "Generated: $(Dates.now())")
    println(io, "EV, paper EVE and alternative EVE read from $params_csv and reports/asal_eve_alt_params.csv")
    println(io, "(not refit; χ² recomputed here). Diffusion RSS fitted here. Free: (a or kappa), b (k = 2). ΔAIC relative to EV RSS.\n")
    @printf(io, "  %-22s %14s %8s %7s %7s %9s %9s %9s %7s %8s\n",
            "Model", "a (m/s) | κ (m²/s)", "b (m)", "T (yr)", "τR (yr)", "χ²", "χ²_ts", "χ²_prof", "χ²_r", "ΔAIC")
    for s in stats
        @printf(io, "  %-22s %14s %8.4f %7.1f %7.2f %9.2f %9.2f %9.2f %7.3f %+8.2f\n",
                s.name, s.kind == :a ? @sprintf("%.3e", s.p) : @sprintf("κ = %.3f", s.p), s.b, s.T / yr, s.tauR / yr,
                s.chi2, s.chi2_ts, s.chi2_prof, s.chi2 / nu, aic(s.chi2) - aic(stats[1].chi2))
    end
    @printf(io, "\n  χ²/N: time series (N=%d) and profile (N=%d)\n", N_ts, N_prof)
    for s in stats
        @printf(io, "  %-22s  ts %.3f   profile %.3f\n", s.name, s.chi2_ts / N_ts, s.chi2_prof / N_prof)
    end
    @printf(io, "\n  Diffusion RSS 1σ (Δχ² ≤ 2.30 projections): κ ∈ [%.3f, %.3f] m²/s, b ∈ [%.4f, %.4f] m, T ∈ [%.1f, %.1f] yr\n",
            k1..., b1..., (b1 ./ V ./ yr)...)
    @printf(io, "  T floor (no repeat 1978.85-2016): b ≥ %.4f m\n", b_floor)
end
CSV.write("reports/asal_foulger_rss_params.csv",
          DataFrame(model = [s.name for s in stats], a_or_kappa = [s.p for s in stats], b = [s.b for s in stats],
                    T_yr = [s.T / yr for s in stats], tau_R_yr = [s.tauR / yr for s in stats],
                    chi2 = [s.chi2 for s in stats], chi2_ts = [s.chi2_ts for s in stats],
                    chi2_prof = [s.chi2_prof for s in stats]))
print(read("reports/asal_foulger_rss_report.txt", String))

# ── Figure ───────────────────────────────────────────────────────────────────
fig = Figure(size = (2600, 2000), fontsize = 36)
t_grid  = collect(range(t_ref_s, (2004 - t0_year) * yr, length = 400))
x_grid  = collect(range(-12e3, 12e3, length = 801))
lab(m, s) = @sprintf("%s  (χ² = %.0f)", m.name, s.chi2)

ax_a = Axis(fig[1, 1], title = "EP00–DF00 baseline change", xlabel = "Year", ylabel = "ΔL (mm)",
            limits = (t0_year, 2005, -80, 580))
ax_b = Axis(fig[1, 2], title = "Velocity profile, τ = 19 yr (Somalia frame)", xlabel = "Distance from rift axis (km)",
            ylabel = "Velocity (mm/yr)", limits = (-12, 12, -2, 22))
ax_c = Axis(fig[2, 1], title = "Time-series residuals (data − model)", xlabel = "Year", ylabel = "Residual (mm)",
            limits = (t0_year, 2005, nothing, nothing))
for (m, s) in zip(models, stats)
    lines!(ax_a, t0_year .+ t_grid ./ yr, tref(t -> m.ts(t, m.p, m.b, V), t_grid), color = m.color,
           linestyle = m.style, linewidth = 4, label = lab(m, s))
    lines!(ax_b, x_grid ./ 1e3, m.pr(x_grid, m.p, m.b, V), color = m.color, linestyle = m.style, linewidth = 4)
    r = obs_dL .- tref(t -> m.ts(t, m.p, m.b, V), obs_t)
    scatterlines!(ax_c, obs_year, r, color = m.color, linestyle = m.style, markersize = 12, linewidth = 2)
end
errorbars!(ax_a, obs_year, obs_dL, obs_sig, color = :black)
scatter!(ax_a, obs_year, obs_dL, color = :black, markersize = 12)
errorbars!(ax_b, prof_x_km, prof_v, prof_sig, color = :black)
scatter!(ax_b, prof_x_km, prof_v, color = :black, markersize = 12)
vlines!(ax_b, [x_center_m / 1e3], color = :gray, linestyle = :dash)
errorbars!(ax_c, obs_year, zeros(N_ts), obs_sig, color = (:black, 0.5))
hlines!(ax_c, [0.0], color = :black)
axislegend(ax_a, position = :rb, labelsize = 30)

ax_d = Axis(fig[2, 2], xscale = log10, xlabel = L"\kappa\ \ (\mathrm{m^2\,s^{-1}})", ylabel = L"b\ \ (\mathrm{m})",
            title = "Diffusion RSS, Δχ² (T = b/V)")
cmap = cgrad(ColorSchemes.bamako100, 20, categorical = true)
hm = heatmap!(ax_d, k_vec, b_vec, G .- cmin, colormap = cmap, colorrange = (0, DCHI2[3] * 1.4),
              highclip = cmap[end], nan_color = :gray80)
for (lev, c) in zip(DCHI2, [:white, :gold, :tomato])
    contour!(ax_d, k_vec, b_vec, G .- cmin, levels = [lev], color = c, linewidth = 3)
end
scatter!(ax_d, [kapR], [bR], color = :magenta, marker = :xcross, markersize = 26)
Colorbar(fig[2, 3], hm, label = L"\Delta\chi^2", ticks = ([0; DCHI2], ["0", "1σ", "2σ", "3σ"]))
for (ax, l) in zip((ax_a, ax_b, ax_c, ax_d), ("(a)", "(b)", "(c)", "(d)"))
    text!(ax, 0.02, 0.98, text = l, space = :relative, align = (:left, :top), fontsize = 44)
end
save("fig/fig_asal_foulger_rss_compare.png", fig, px_per_unit = 2)
println("Saved fig/fig_asal_foulger_rss_compare.png")
