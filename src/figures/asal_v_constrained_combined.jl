using CairoMakie, CSV, DataFrames, Printf, ColorSchemes, LaTeXStrings

include("asal_v_constrained_common.jl")   # data, V, predictions (EVE: converged split forms), joint_chi2_raw

# Asal, V-constrained RSS (T = b/V, V = 13 mm/yr): one figure, four panels,
# same layout as src/figures/krafla_v_constrained_combined.jl.
#   (a) EP00–DF00 baseline time series, (b) velocity profile at τ = 19 yr,
#       with the joint EV, EVE and diffusion RSS fits;
#   (c)-(e) whole-grid joint χ² maps for EV, EVE and diffusion (landscape_panels.jl); the grids
#       start at the T_min floor (no repeat intrusion 1978–2016).
#
# Best fits and chi^2 grids are read from reports/asal_rss_fits.csv and
# reports/asal_rss_grids.jls (src/figures/asal_rss_fits.jl, run that first); nothing is
# refitted here. The landscape panels show the fine grid of that script, cropped to the
# 3-sigma region plus a margin.
include("rss_fit_common.jl")
include("landscape_panels.jl")
const SITE = "asal"
mkpath("fig")

V      = only(V_cases).V
fits   = CSV.read("reports/asal_rss_fits.csv", DataFrame)
grids  = load_rss_grids("asal")
best(model) = only(eachrow(filter(r -> r.model == model, fits)))
ev_p, eve_p = (a = best("EV RSS").p, b = best("EV RSS").b), (a = best("EVE RSS").p, b = best("EVE RSS").b)
dif_p = (kappa = best("Diffusion RSS").p, b = best("Diffusion RSS").b)

const DCHI2 = [2.30, 6.17, 11.83]

panels = map((("EV", "EV RSS"), ("EVE", "EVE RSS"))) do (name, key)
    g = grids[key]
    a_vec, b_vec, D = crop_to_contour(g.fine_grid, g.chi2)
    (; name, title = key, a_vec, b_vec, D, a_fit = g.p, b_fit = g.b)
end

# ── Figure ───────────────────────────────────────────────────────────────────
fig = Figure(size = (3000, 2400), fontsize = 38)
top = fig[1, 1] = GridLayout()
bot = fig[2, 1] = GridLayout()

t_yr_grid = range(0.05, stop = 26.0, length = 400)
t_s_grid  = t_yr_grid .* yr
x_half_km = 30.0                       # profile panel extent, well beyond the stations (|x| <= 9 km)
x_grid_km = collect(range(-x_half_km, x_half_km, length = 2401))
x_grid_m  = x_grid_km .* 1e3

ax_a = Axis(top[1, 1], xlabel = "Year", ylabel = "EP00–DF00 distance change (mm)",
            title = "Vigny et al. (2007), baseline EP00–DF00", limits = (t0_year - 1, 2005, -80, 580))
ax_b = Axis(top[1, 2], xlabel = "Distance from rift axis (km)",
            ylabel = "Velocity, Somalia frame (mm yr⁻¹)",
            title = "Vigny et al. (2007), profile, τ = 19 yr", limits = (-x_half_km, x_half_km, -2, 22))

lines!(ax_a, t_yr_grid .+ t0_year, tref(t -> pred_ts_ev(t, ev_p.a, ev_p.b, V), t_s_grid),
       color = :purple, linewidth = 3, label = "EV RSS")
lines!(ax_a, t_yr_grid .+ t0_year, tref(t -> pred_ts_eve(t, eve_p.a, eve_p.b, V), t_s_grid),
       color = :navy, linewidth = 3, label = "EVE RSS")
lines!(ax_a, t_yr_grid .+ t0_year, tref(t -> pred_ts_dif(t, dif_p.kappa, dif_p.b, V), t_s_grid),
       color = :darkorange, linewidth = 3, linestyle = :dash, label = "Diffusion RSS")
errorbars!(ax_a, obs_year, obs_dL, obs_sig, color = :black)
scatter!(ax_a, obs_year, obs_dL, color = :black, markersize = 12, label = "Vigny et al. (2007)")
axislegend(ax_a, position = :rb, framevisible = true, labelsize = 30)

lines!(ax_b, x_grid_km, pred_prof_ev(x_grid_m, ev_p.a, ev_p.b, V), color = :purple, linewidth = 3)
lines!(ax_b, x_grid_km, pred_prof_eve(x_grid_m, eve_p.a, eve_p.b, V), color = :navy, linewidth = 3)
lines!(ax_b, x_grid_km, pred_prof_dif(x_grid_m, dif_p.kappa, dif_p.b, V), color = :darkorange, linewidth = 3,
       linestyle = :dash)
vlines!(ax_b, [0.0], color = (:gray, 0.6), linestyle = :dot, linewidth = 2)
vlines!(ax_b, [x_center_m / 1000], color = (:black, 0.5), linestyle = :dash, linewidth = 2)
errorbars!(ax_b, prof_x_km, prof_v, prof_sig, color = :black, whiskerwidth = 8)
# EP00 and DF00, the baseline of panel (a), are profile points of Vigny et al. (2007), Fig. 5:
# profile 2 (squares, "EP00 - SN00 - DF00"). DF00 is labelled there (+2.7 km); EP00 is the
# unlabelled square on the SW flank (-1.8 km). Check with their Table 1 (Somalia frame),
# projected on the profile azimuth N45E: EP00 (5.2 E, 0.6 N) -> 4.1 mm/yr, DF00 (9.0 E, 9.3 N)
# -> 12.9 mm/yr; digitised points 5 (3.95 mm/yr) and 11 (12.75 mm/yr) of data/asal_profile.csv.
sta = [(name = "EP00", point = 5), (name = "DF00", point = 11)]
i_sta = [findfirst(==(s.point), df_prof.Point) for s in sta]
i_oth = setdiff(eachindex(prof_x_km), i_sta)
scatter!(ax_b, prof_x_km[i_oth], prof_v[i_oth], color = :black, markersize = 12,
         label = "Vigny et al. (2007)")
scatter!(ax_b, prof_x_km[i_sta], prof_v[i_sta], marker = :utriangle, markersize = 24,
         color = :crimson, strokecolor = :black, strokewidth = 1, label = "EP00, DF00 (baseline in a)")
axislegend(ax_b, position = :rb, framevisible = true, labelsize = 30)
# Labels offset in pixels, so they stay next to the markers whatever the x extent.
text!(ax_b, prof_x_km[i_sta], prof_v[i_sta], text = [s.name for s in sta],
      offset = [(-18, -22), (18, 22)], align = [(:right, :top), (:left, :bottom)],
      fontsize = 30, color = :crimson)

# Row 2: whole-grid chi^2 maps (landscape_panels.jl), EV, EVE and diffusion.
ax_land = Axis[]
hm = nothing
for (k, key) in enumerate(("EV RSS", "EVE RSS", "Diffusion RSS"))
    ax, h = landscape_panel!(bot[1, k], grids, key, SITE; title = "$key, χ²_min = $(round(grids[key].chi2, digits = 1))")
    push!(ax_land, ax); global hm = h
end
Colorbar(bot[1, 4], hm, label = L"\chi^2 - \chi^2_{\min,\mathrm{EV}}")
le, ll = landscape_legend_elements()
Legend(fig[3, 1], le, ll, orientation = :horizontal, framevisible = true, labelsize = 30, nbanks = 2)
rowsize!(fig.layout, 1, Relative(0.47))

for (ax, lab) in zip([ax_a, ax_b, ax_land...], ["(a)", "(b)", "(c)", "(d)", "(e)"])
    text!(ax, 0.02, 0.98, text = lab, space = :relative, align = (:left, :top), fontsize = 44,
          color = lab in ("(c)", "(d)", "(e)") ? :white : :black)
end

save("fig/fig_asal_v_constrained_combined.png", fig, px_per_unit = 2)
println("fig/fig_asal_v_constrained_combined.png saved")
