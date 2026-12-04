# Global chi^2 maps of the RSS fits, whole 201 x 201 grids of krafla_rss_fits.jl and
# asal_rss_fits.jl (no refitting). Rows: Krafla, Asal. Columns: EV, EVE, diffusion.
# Colour: Delta chi^2 relative to the EV minimum of the site (log scale), so the three panels of
# a row are directly comparable; one colour range per site covering its whole grid (no clipping). Contours: Delta chi^2 to each model's own minimum = 11.83
# (3 sigma), 100 and 1000. Markers: EV and EVE best fits on both a-panels. The grids start at the
# floor of b (T floor), so no cell is masked.
# Also prints chi^2_EVE at the EV best fit and chi^2_EV at the EVE best fit.
# Writes fig/fig_rss_global_landscapes.png.
# Run with:  julia -t auto --project=. src/figures/rss_global_landscapes.jl
using CairoMakie, CSV, DataFrames, Printf, ColorSchemes, LaTeXStrings
include("asal_v_constrained_common.jl")   # Asal data/predictions; also loads viscous.jl, maxwell.jl, parameters.jl
include("../models/maxwell_fastq.jl")
include("rss_fit_common.jl")
mkpath("fig")

# ── Cross-evaluation: each a-model at the other's best fit ───────────────────
# Krafla
yrK = 3600.0 * 24 * 365; VK = 0.018 / yrK
F = CSV.read("data/extracted_data.csv", DataFrame); Hh = CSV.read("data/hofton.csv", DataFrame)
xf, uf, sf = F.X .* 1e3, F.Y ./ 100, F.SD ./ 100
xh, uh, sh = Hh.X .* 1e3, Hh.Y ./ 100, Hh.SD ./ 100
tf = ((1987 - 1975) * yrK, (1990 - 1975) * yrK); th = ((1987 - 1975) * yrK, (1992 - 1975) * yrK)
ell = H / (1 - nu_L); Qf, Qh = EVEFastQ(xf, ell), EVEFastQ(xh, ell)
function chi2K(pf, ph)
    w = 1 ./ sh .^ 2; c = sum(w .* (uh .- ph)) / sum(w)
    sum(((uf .- pf) ./ sf) .^ 2) + sum(((uh .- ph .- c) ./ sh) .^ 2)
end
chi2K_ev(a, b)  = chi2K(diff_css(xf, tf..., b, VK, a), diff_css(xh, th..., b, VK, a))
chi2K_eve(a, b) = chi2K(eve_rss_du(Qf, tf..., a, b, VK), eve_rss_du(Qh, th..., a, b, VK))
# Asal
VA = V_cases[1].V
chi2A_ev(a, b)  = joint_chi2_raw(pred_ts_ev,  pred_prof_ev,  a, b, VA)
chi2A_eve(a, b) = joint_chi2_raw(pred_ts_eve, pred_prof_eve, a, b, VA)

sites = [(name = "Krafla", key = "krafla", ev = chi2K_ev, eve = chi2K_eve),
         (name = "Asal",   key = "asal",   ev = chi2A_ev, eve = chi2A_eve)]
println("Cross-evaluation (chi^2 of each a-model at the other's best fit):")
cross = Dict{String,Any}()
for s in sites
    g = load_rss_grids(s.key)
    ev, eve = g["EV RSS"], g["EVE RSS"]
    c1, c2 = s.eve(ev.p, ev.b), s.ev(eve.p, eve.b)
    @printf("  %-6s EV best  (a = %.3e, b = %.3f): chi2_EV = %.2f, chi2_EVE = %.2f (Delta = %+.1f from EVE min %.2f)\n",
            s.name, ev.p, ev.b, ev.chi2, c1, c1 - eve.chi2, eve.chi2)
    @printf("  %-6s EVE best (a = %.3e, b = %.3f): chi2_EVE = %.2f, chi2_EV = %.2f (Delta = %+.1f from EV min %.2f)\n",
            s.name, eve.p, eve.b, eve.chi2, c2, c2 - ev.chi2, ev.chi2)
    cross[s.key] = (g = g, ev = ev, eve = eve)
end

# ── Figure ───────────────────────────────────────────────────────────────────
fig  = Figure(size = (3000, 1900), fontsize = 34)
cmap = cgrad(:viridis)
site_range = Dict("krafla" => (1e-1, 2e5), "asal" => (1e-1, 1e8))   # cover each site's whole grid, no clipping
levels_own = [DCHI2_3S, 100.0, 1000.0]
hm = nothing
for (row, s) in enumerate(sites)
    g, ev, eve = cross[s.key].g, cross[s.key].ev, cross[s.key].eve
    cref = ev.chi2
    crange = site_range[s.key]
    for (col, (key, plab)) in enumerate((("EV RSS", L"a\ (\mathrm{m\,s^{-1}})"), ("EVE RSS", L"a\ (\mathrm{m\,s^{-1}})"),
                                         ("Diffusion RSS", L"\kappa\ (\mathrm{m^2\,s^{-1}})")))
        m  = g[key]; gg = m.global_grid
        D  = gg.G .- cref
        Dc = max.(D, crange[1])
        ax = Axis(fig[row, col], xscale = log10, yscale = log10, xlabel = plab, ylabel = L"b\ (\mathrm{m})",
                  title = "$(s.name), $key: χ²_min = $(round(m.chi2, digits = 1))")
        global hm = heatmap!(ax, gg.p, gg.b, Dc, colormap = cmap, colorscale = log10, colorrange = crange,
                             nan_color = (:gray, 0.6))
        own = gg.G .- m.chi2
        for (lev, ls) in zip(levels_own, (:solid, :dash, :dot))
            contour!(ax, gg.p, gg.b, own, levels = [lev], color = :red, linewidth = 2.5, linestyle = ls)
        end
        if col <= 2
            scatter!(ax, [ev.p], [ev.b], color = :white, marker = :circle, markersize = 22, strokecolor = :black, strokewidth = 2)
            scatter!(ax, [eve.p], [eve.b], color = :cyan, marker = :diamond, markersize = 22, strokecolor = :black, strokewidth = 2)
        else
            scatter!(ax, [m.p], [m.b], color = :orange, marker = :star5, markersize = 28, strokecolor = :black, strokewidth = 2)
        end
    end
    Colorbar(fig[row, 4], hm, label = L"\chi^2 - \chi^2_{\min,\mathrm{EV}}")
end
Legend(fig[3, 1:3],
       [LineElement(color = :red, linestyle = :solid, linewidth = 2.5), LineElement(color = :red, linestyle = :dash, linewidth = 2.5),
        LineElement(color = :red, linestyle = :dot, linewidth = 2.5),
        MarkerElement(color = :white, marker = :circle, markersize = 22, strokecolor = :black, strokewidth = 2),
        MarkerElement(color = :cyan, marker = :diamond, markersize = 22, strokecolor = :black, strokewidth = 2),
        MarkerElement(color = :orange, marker = :star5, markersize = 28, strokecolor = :black, strokewidth = 2)],
       ["Δχ² to own min = 11.83 (3σ)", "= 100", "= 1000", "EV best fit", "EVE best fit", "Diffusion best fit"], orientation = :horizontal, framevisible = true, labelsize = 28, nbanks = 2)
save("fig/fig_rss_global_landscapes.png", fig, px_per_unit = 2)
println("fig/fig_rss_global_landscapes.png saved")
