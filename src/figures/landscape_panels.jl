# Whole-grid chi^2 map panel, shared by krafla_v_constrained_combined.jl (Fig. 9),
# asal_v_constrained_combined.jl (Fig. 10) and rss_global_landscapes.jl.
# Colour: chi^2 - chi^2_min of the site's EV RSS (log scale), so the panels of one site are
# directly comparable. Contours: Delta chi^2 to the model's own minimum = 11.83 (3 sigma, solid),
# 100 (dashed) and 1000 (dotted). Markers: EV and EVE best fits on the a-panels, the model's own
# best fit on the kappa-panel. Uses the global grids saved by krafla_rss_fits.jl / asal_rss_fits.jl.
using CairoMakie, LaTeXStrings

const LANDSCAPE_LEVELS = [11.83, 100.0, 1000.0]
const LANDSCAPE_STYLES = (:solid, :dash, :dot)
const LANDSCAPE_CMAP   = cgrad(:viridis)
const SITE_CRANGE      = Dict("krafla" => (1e-1, 2e5), "asal" => (1e-1, 1e8))   # whole grid, no clipping

function landscape_panel!(pos, grids, key, site; title = key)
    m, ev, eve = grids[key], grids["EV RSS"], grids["EVE RSS"]
    gg = m.global_grid
    crange = SITE_CRANGE[site]
    xlab = startswith(key, "Diffusion") ? L"\kappa\ (\mathrm{m^2\,s^{-1}})" : L"a\ (\mathrm{m\,s^{-1}})"
    ax = Axis(pos, xscale = log10, yscale = log10, xlabel = xlab, ylabel = L"b\ (\mathrm{m})", title = title)
    D  = max.(gg.G .- ev.chi2, crange[1])
    hm = heatmap!(ax, gg.p, gg.b, D, colormap = LANDSCAPE_CMAP, colorscale = log10, colorrange = crange,
                  nan_color = (:gray, 0.6))
    own = gg.G .- m.chi2
    for (lev, ls) in zip(LANDSCAPE_LEVELS, LANDSCAPE_STYLES)
        contour!(ax, gg.p, gg.b, own, levels = [lev], color = :red, linewidth = 2.5, linestyle = ls)
    end
    if startswith(key, "Diffusion")
        scatter!(ax, [m.p], [m.b], color = :orange, marker = :star5, markersize = 28, strokecolor = :black, strokewidth = 2)
    else
        scatter!(ax, [ev.p], [ev.b], color = :white, marker = :circle, markersize = 22, strokecolor = :black, strokewidth = 2)
        scatter!(ax, [eve.p], [eve.b], color = :cyan, marker = :diamond, markersize = 22, strokecolor = :black, strokewidth = 2)
    end
    ax, hm
end

landscape_legend_elements() = (
    vcat([LineElement(color = :red, linestyle = s, linewidth = 2.5) for s in LANDSCAPE_STYLES],
    [MarkerElement(color = :white, marker = :circle, markersize = 22, strokecolor = :black, strokewidth = 2),
     MarkerElement(color = :cyan, marker = :diamond, markersize = 22, strokecolor = :black, strokewidth = 2),
     MarkerElement(color = :orange, marker = :star5, markersize = 28, strokecolor = :black, strokewidth = 2)]),
    ["Δχ² to own min = 11.83 (3σ)", "= 100", "= 1000", "EV best fit", "EVE best fit", "Diffusion best fit"])
