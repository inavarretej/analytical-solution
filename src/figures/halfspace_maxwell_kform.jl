include("halfspace_common.jl")

# Paper Figs. 7 (EVE STEP) and 8 (EVE RSS), official version since 2026-11-10.
# Interior velocity as a single k-integral (get_v?_*_interior in maxwell.jl) instead of the nested
# theta convolution of the former halfspace_{step,css}_maxwell_contour.jl (deleted 2026-11-10; their
# cached fields remain in cache/*_maxwell_contour_*.jls). Same layout, grids, colour range and
# plotting routine as those scripts.
# The first row is computed directly at t = first_t_over_tau_R * tau_R (no 0+ limit); the surface
# forms use the exact large-k split (get_*_split). At the end, each grid is compared with the cached
# fields of the former scripts when they exist.
# Run with:  julia -t auto --project=. src/figures/halfspace_maxwell_kform.jl
const first_t_over_tau_R = 1e-4
using Statistics

# A surface velocity that also knows its time, so the interior kernels can reach it through plot_model_rows!
struct StepV; tau::Float64; end
(s::StepV)(x) = get_v_relax_split(x, s.tau, b_nom, a_nom, tau_R)
struct RssV; tau::Float64; T::Float64; end
(s::RssV)(x) = get_v_css_maxwell_split(x, s.tau, b_nom, b_nom / s.T, a_nom, tau_R)

hvx_kform(x, z, V::StepV) = z == 0 ? V(x) : get_vx_relax_interior(x, z, V.tau, b_nom, a_nom, tau_R)
hvz_kform(x, z, V::StepV) = z == 0 ? 0.0 : get_vz_relax_interior(x, z, V.tau, b_nom, a_nom, tau_R)
hvx_kform(x, z, V::RssV) = z == 0 ? V(x) : get_vx_css_maxwell_interior(x, z, V.tau, b_nom, b_nom / V.T, a_nom, tau_R)
hvz_kform(x, z, V::RssV) = z == 0 ? 0.0 : get_vz_css_maxwell_interior(x, z, V.tau, b_nom, b_nom / V.T, a_nom, tau_R)

function step_figure(; fontsize = 30, zoom_extent = (10e3, 10e3))
    mult = [first_t_over_tau_R, 0.25, 0.5, 1.0, 2.0, 3.0]
    taus, labels = mult .* tau_R, ["$(m)·τ_R" for m in mult]
    fig = Figure(size = (2000 * 1.5, 430 * n_rows), fontsize = fontsize)
    plot_model_rows!(fig, taus, labels, tau -> StepV(tau), tau -> (x -> get_u_relax_split(x, tau, b_nom, a_nom, tau_R));
        orientation = :vertical, fontsize = fontsize, interior_panel = :contour, zoom_extent = zoom_extent,
        title = "EVE STEP model", colorbar_label = "|v| / (b/τ_R)  (dimensionless)",
        vel_nondim = tau_R / b_nom, vel_symbol = "(b/τ_R)", disp_nondim = 1 / b_nom, disp_symbol = "b",
        u_lim = 2.0, vel_lim = 2.0, length_scale = H, length_symbol = "H", guide_formula = nothing, time_symbol = "t",
        color_min = 0.01, color_max = 1.0, ref_speed = 0.01, colorscale = log10,
        hvx = hvx_kform, hvz = hvz_kform, cache_prefix = "step_maxwell_kform")
    save("fig/fig_halfspace_step_maxwell_kform.png", fig, px_per_unit = 2)
    println("Saved: fig/fig_halfspace_step_maxwell_kform.png")
end

function rss_figure(; fontsize = 30, zoom_extent = (10e3, 10e3))
    T = 5.0 * tau_R
    first_ph = first_t_over_tau_R / 5
    mult = [first_ph, 0.2, 0.4, 0.6, 0.8, 0.99]
    taus = mult .* T
    labels = ["$(first_t_over_tau_R)·τ_R"; ["$(m)·T" for m in mult[2:end]]]
    vp = b_nom / T
    fig = Figure(size = (2000 * 1.5, 430 * n_rows), fontsize = fontsize)
    plot_model_rows!(fig, taus, labels, tau -> RssV(tau, T), tau -> (x -> get_u_css_maxwell_split(x, tau, b_nom, vp, a_nom, tau_R));
        orientation = :vertical, fontsize = fontsize, interior_panel = :contour, zoom_extent = zoom_extent,
        title = "EVE RSS model (T = $(round(T / yr, digits = 1)) yr = 5·τ_R)", colorbar_label = "|v| / V  (dimensionless)",
        vel_nondim = T / b_nom, vel_symbol = "V", disp_nondim = 1 / b_nom, disp_symbol = "b",
        u_lim = 2.0, vel_lim = 2.0, length_scale = a_nom * T, length_symbol = "aT", guide_formula = nothing,
        color_min = 0.01, color_max = 1.0, ref_speed = 0.5, colorscale = log10,
        hvx = hvx_kform, hvz = hvz_kform, cache_prefix = "css_maxwell_kform")
    save("fig/fig_halfspace_css_maxwell_kform.png", fig, px_per_unit = 2)
    println("Saved: fig/fig_halfspace_css_maxwell_kform.png")
end

@time step_figure()
@time rss_figure()

# Same |v| as the old nested convolution? Row 1 differs by construction (0+ against a finite time).
println("\nRelative difference of |v| against the cached fields of the old scripts (median, 99th percentile, max):")
for (new, old) in (("step_maxwell_kform", "step_maxwell_contour"), ("css_maxwell_kform", "css_maxwell_contour")), grid in ("dense", "zoom"), i in 1:6
    pa, pb = joinpath("cache", "$(new)_$(grid)_$(i).jls"), joinpath("cache", "$(old)_$(grid)_$(i).jls")
    (isfile(pa) && isfile(pb)) || continue
    A, B = deserialize(pa), deserialize(pb)
    size(A) == size(B) || (println("  $new $grid $i: sizes differ"); continue)
    d = vec(abs.(A .- B) ./ max.(abs.(B), 1e-12))
    println("  ", rpad("$new $grid $i", 34), round(median(d), sigdigits = 2), "  ", round(quantile(d, 0.99), sigdigits = 2), "  ", round(maximum(d), sigdigits = 2))
end
