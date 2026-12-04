using CairoMakie, LaTeXStrings, DelimitedFiles, Printf

# Rheological trade-off in (H, η) for the EV RSS fits, Krafla (a) and Asal (b),
# in one two-panel figure. Merges rheology_1sigma_krafla.jl and
# rheology_1sigma_asal.jl (2026-11-25). Best-fit a and its raw 1σ range
# (Δχ² ≤ 2.30 projected onto a) are read from the RSS fits written by
# krafla_rss_fits.jl / asal_rss_fits.jl, so the figure follows Table 1.

mkpath("fig")

# ── Constants ─────────────────────────────────────────────────────────────────
ν        = 0.25
E_ref    = 40e9
E_min    = 20e9
E_max    = 80e9
H_ref_km = 10.0

function rss_fit(path, model)
    d, h = readdlm(path, ',', header = true)
    h = vec(h)
    row = findfirst(==(model), d[:, 1])
    col(name) = Float64(d[row, findfirst(==(name), h)])
    return (a = col("p"), lo = col("p_lo_raw"), hi = col("p_hi_raw"))
end
ev_fit(path) = rss_fit(path, "EV RSS")

# Diffusion (channel) model of Foulger et al. (1992), eq. (diffusion):
#   κ = E H h_c / [η (1 − ν²)]   ⇒   H = κ η (1 − ν²) / (E h_c).
# The fitted κ fixes H h_c / η, not H / η: each channel thickness h_c gives a
# different curve in (H, η), so the diffusion fit alone does not determine η
# even when H is known. Drawn at the best-fit κ of the diffusion RSS, E = 40 GPa.
h_c_km = [1.0, 3.0, 10.0, 30.0]
H_dif(η, κ, h_c, E) = κ * η * (1 - ν^2) / (E * h_c) / 1e3
η_dif(H_km, κ, h_c, E) = E * (H_km * 1e3) * h_c / (κ * (1 - ν^2))

dif_labels = Any[]

function plot_diffusion!(ax, κ, site)
    for (i, hc) in enumerate(h_c_km)
        hc_m = hc * 1e3
        lines!(ax, η_log, clip(H_dif.(η_vals, κ, hc_m, E_ref)),
               color = (:black, 0.75), linewidth = 2, linestyle = :dashdot)
        # Label placed on the curve and rotated along it once the layout is
        # known (see label_diffusion!): at H = 24 km, or just inside the right
        # edge for curves that leave the axis through it.
        H_l = min(24.0, H_dif(10^20.7, κ, hc_m, E_ref))
        push!(dif_labels, (ax, log10(η_dif(H_l, κ, hc_m, E_ref)), H_l, hc))
    end
    println("$site diffusion RSS: κ = $(round(κ, sigdigits = 3)) m²/s; η at H = 10 km, E = 40 GPa: ",
            join(["h_c = $(Int(hc)) km → $(round(η_dif(10.0, κ, hc * 1e3, E_ref), sigdigits = 2))" for hc in h_c_km], ", "))
    return LineElement(color = (:black, 0.75), linewidth = 2, linestyle = :dashdot),
           rich("Diffusion RSS, κ = $(@sprintf("%.3g", κ)) m² s⁻¹, one curve per h", subscript("c"))
end

η_log  = collect(range(17.0, 21.0, length = 800))
η_vals = 10 .^ η_log
H_iso(η, a, E) = 2 * a * η * (1 - ν^2) / E / 1e3
clip(v) = clamp.(v, 0.0, 30.0)
η_pt(a, E) = E * (H_ref_km * 1e3) / (2 * a * (1 - ν^2))

# Iso-a band, best-fit point at H = 10 km and its 1σ error bar, for one site.
# Returns the best-fit line element for the legend.
function plot_trade_off!(ax, fit, col, site)
    H_best   = H_iso.(η_vals, fit.a,  E_ref)
    H_in_lo  = H_iso.(η_vals, fit.lo, E_ref)
    H_in_hi  = H_iso.(η_vals, fit.hi, E_ref)
    H_out_lo = H_iso.(η_vals, fit.lo, E_max)   # smallest a, largest E → lowest H
    H_out_hi = H_iso.(η_vals, fit.hi, E_min)   # largest a, smallest E → highest H

    band!(ax, η_log, clip(H_out_lo), clip(H_out_hi), color = (col, 0.10))
    band!(ax, η_log, clip(H_in_lo),  clip(H_in_hi),  color = (col, 0.35))
    lines!(ax, η_log, clip(H_best), color = col, linewidth = 3)
    lines!(ax, η_log, clip(H_in_lo), color = (col, 0.55), linewidth = 1.2, linestyle = :dash)
    lines!(ax, η_log, clip(H_in_hi), color = (col, 0.55), linewidth = 1.2, linestyle = :dash)

    hlines!(ax, [H_ref_km], color = (:black, 0.45), linewidth = 1.5, linestyle = :dash)
    text!(ax, 17.08, 10.4; text = L"H = 10\ \mathrm{km}", fontsize = 28, color = :black,
          align = (:left, :bottom))

    η_best = η_pt(fit.a,  E_ref)
    η_lo   = η_pt(fit.hi, E_ref)   # larger a → smaller η
    η_hi   = η_pt(fit.lo, E_ref)
    scatter!(ax, [log10(η_best)], [H_ref_km], color = col, markersize = 14, strokewidth = 0)
    errorbars!(ax, [log10(η_best)], [H_ref_km],
        [log10(η_best) - log10(η_lo)], [log10(η_hi) - log10(η_best)],
        direction = :x, color = col, linewidth = 2.5, whiskerwidth = 10)

    e  = floor(Int, log10(η_best))
    mant = round(η_best / 10.0^e, digits = 1)
    text!(ax, log10(η_best) + 0.08, H_ref_km - 0.6;
        text = L"%$(mant)\times10^{%$(e)}\ \mathrm{Pa\,s}", color = col, fontsize = 28,
        align = (:left, :top))

    # Same numbers as §5.4: 1σ from a alone, and a + E in quadrature (log space).
    σ_a = (log10(fit.a / fit.lo) + log10(fit.hi / fit.a)) / 2
    σ_E = log10(E_max / E_ref)
    σ_η = sqrt(σ_a^2 + σ_E^2)
    println("$site: a* = $(round(fit.a, sigdigits = 4)) m/s, 1σ [$(round(fit.lo, sigdigits = 4)), $(round(fit.hi, sigdigits = 4))]")
    println("   η(H = 10 km, E = 40 GPa) = $(round(η_best, sigdigits = 3)) Pa s, ",
            "1σ (a) [$(round(η_lo, sigdigits = 3)), $(round(η_hi, sigdigits = 3))], ",
            "a + E [$(round(η_best * 10^(-σ_η), sigdigits = 2)), $(round(η_best * 10^σ_η, sigdigits = 2))]")

    a_str = @sprintf("%.2f", fit.a * 1e5)
    return LineElement(color = col, linewidth = 3), "EV RSS, a = $(a_str) × 10⁻⁵ m s⁻¹"
end

krafla = ev_fit("reports/krafla_rss_fits.csv")
asal   = ev_fit("reports/asal_rss_fits.csv")
κ_krafla = rss_fit("reports/krafla_rss_fits.csv", "Diffusion RSS").a
κ_asal   = rss_fit("reports/asal_rss_fits.csv",   "Diffusion RSS").a

# ── Figure ────────────────────────────────────────────────────────────────────
fig = Figure(size = (2800, 1200), fontsize = 34, figure_padding = (20, 70, 20, 20))

axis_kw = (xlabel = L"\eta\ \ (\mathrm{Pa\,s})",
           xticks = (17:21, [L"10^{%$i}" for i in 17:21]),
           limits = (17.0, 21.0, 0.0, 30.0))
ax_k = Axis(fig[1, 1]; ylabel = L"H\ \ (\mathrm{km})", axis_kw...)
ax_a = Axis(fig[1, 2]; axis_kw...)
linkyaxes!(ax_k, ax_a)
hideydecorations!(ax_a, grid = false, ticks = false)

# ── (a) Krafla ────────────────────────────────────────────────────────────────
k_dif = plot_diffusion!(ax_k, κ_krafla, "Krafla")
k_line, k_lab = plot_trade_off!(ax_k, krafla, :firebrick, "Krafla")

# Foulger et al. (1992): η = 0.3–2e19 Pa s for an elastic layer of 8–30 km over
# a thin viscous channel (Nature 358, p. 490). Heki et al. (1993): same layer,
# κ ≈ 10 m²/s, revised η = 0.3–2e18 Pa s (p. 14,293). Channel viscosities, not
# half-space viscosities, so drawn as open dashed boxes.
lit_k = Any[]
for (η_lo, η_hi, col, lab) in ((0.3e19, 2.0e19, :darkorange, "Foulger et al. (1992), channel"),
                               (0.3e18, 2.0e18, :teal,       "Heki et al. (1993), channel"))
    poly!(ax_k, Rect(log10(η_lo), 8.0, log10(η_hi) - log10(η_lo), 22.0),
        color = (col, 0.12), strokecolor = col, strokewidth = 2.0, linestyle = :dash)
    push!(lit_k, (PolyElement(color = (col, 0.12), strokecolor = col, strokewidth = 2.0,
                              linestyle = :dash), lab))
end

# Hofton & Foulger (1996): η = 1.1e18 Pa s, H = 10 km (Maxwell half-space).
scatter!(ax_k, [log10(1.1e18)], [H_ref_km], color = :white, strokecolor = :darkslategray,
    strokewidth = 2.0, markersize = 18, marker = :rect)
push!(lit_k, (MarkerElement(marker = :rect, color = :white, strokecolor = :darkslategray,
                            strokewidth = 2.0, markersize = 18), "Hofton & Foulger (1996)"))

# Wright et al. (2012), review: η = 1–3e18 Pa s, H ≈ 10 km (cites Hofton & Foulger
# 1996 and Heki et al. 1993). Drawn at H = 11 km to avoid the Hofton marker.
η_wr_lo, η_wr_hi = log10(1.0e18), log10(3.0e18)
η_wr_mid = (η_wr_lo + η_wr_hi) / 2
errorbars!(ax_k, [η_wr_mid], [11.0], [η_wr_mid - η_wr_lo], [η_wr_hi - η_wr_mid],
    direction = :x, color = :darkslategray, linewidth = 2.0, whiskerwidth = 8)
scatter!(ax_k, [η_wr_mid], [11.0], color = :white, strokecolor = :darkslategray,
    strokewidth = 2.0, markersize = 18, marker = :circle)
push!(lit_k, (MarkerElement(marker = :circle, color = :white, strokecolor = :darkslategray,
                            strokewidth = 2.0, markersize = 18), "Wright et al. (2012), review"))

# Sigmundsson (1991): upper bound η ≤ 1e19 Pa s (post-glacial rebound), H = 10 km.
scatter!(ax_k, [log10(1.0e19)], [H_ref_km], color = :white, strokecolor = :darkslategray,
    strokewidth = 2.0, markersize = 20, marker = :ltriangle)
push!(lit_k, (MarkerElement(marker = :ltriangle, color = :white, strokecolor = :darkslategray,
                            strokewidth = 2.0, markersize = 20), "Sigmundsson (1991), η ≤ 10¹⁹ Pa s"))

# ── (b) Asal ──────────────────────────────────────────────────────────────────
a_dif = plot_diffusion!(ax_a, κ_asal, "Asal")
a_line, a_lab = plot_trade_off!(ax_a, asal, :royalblue, "Asal")
lit_a = Any[]

# Nooner et al. (2009), Dabbahu: best fit η = 5.2e18 Pa s, H = 13.2 km (p. 3).
scatter!(ax_a, [log10(5.2e18)], [13.2], color = :forestgreen, markersize = 16,
    marker = :diamond, strokewidth = 0)
push!(lit_a, (MarkerElement(marker = :diamond, color = :forestgreen, markersize = 16),
              "Nooner et al. (2009), Dabbahu"))

# Wright et al. (2012), Dabbahu: 4.5–6.0e18 Pa s below a 12–15 km lid (p. 4,
# quoting Nooner et al. 2009). Checked 2026-11-16.
poly!(ax_a, Rect(log10(4.5e18), 12.0, log10(6.0e18) - log10(4.5e18), 3.0),
    color = (:crimson, 0.10), strokecolor = :crimson, strokewidth = 2.0)
push!(lit_a, (PolyElement(color = (:crimson, 0.10), strokecolor = :crimson, strokewidth = 2.0),
              "Wright et al. (2012), Dabbahu"))

# Hamling et al. (2014), Dabbahu with magmatic sources: η = 10^18.5 Pa s for a
# 15–30 km elastic lid (GJI 197, p. 42). Checked 2026-11-16.
rangebars!(ax_a, [18.5], [15.0], [30.0], color = :purple, linewidth = 2.5, whiskerwidth = 12)
scatter!(ax_a, [18.5], [22.5], color = :purple, markersize = 14, marker = :rect, strokewidth = 0)
push!(lit_a, (MarkerElement(marker = :vline, color = :purple, markersize = 30),
              "Hamling et al. (2014), Dabbahu"))

# Cattin et al. (2005), Asal: near-axis effective η = 0.5–1e18 Pa s, first 6–8 yr
# after rifting; H = 3–12 km (seismogenic thickness, Fieale to off-axis).
poly!(ax_a, Rect(log10(0.5e18), 3.0, log10(1.0e18) - log10(0.5e18), 9.0),
    color = (:darkorange, 0.20), strokecolor = :darkorange, strokewidth = 2.0)
push!(lit_a, (PolyElement(color = (:darkorange, 0.20), strokecolor = :darkorange, strokewidth = 2.0),
              "Cattin et al. (2005), Asal near-axis"))

# ── Legends below each panel, panel labels ───────────────────────────────────
for (pos, line, lab, dif, lit) in ((fig[2, 1], k_line, k_lab, k_dif, lit_k), (fig[2, 2], a_line, a_lab, a_dif, lit_a))
    elems = Any[line; dif[1]; first.(lit)]
    labs  = Any[lab;  dif[2]; last.(lit)]
    Legend(pos, elems, labs, framevisible = true, labelsize = 28, nbanks = 2,
           orientation = :vertical, tellheight = true, tellwidth = false,
           patchsize = (40, 28), colgap = 24, rowgap = 6, valign = :top)
end
for (i, lab) in enumerate(("(a) Krafla", "(b) Asal"))
    Label(fig[1, i, TopLeft()], lab, fontsize = 36, font = :bold,
          padding = (0, 0, 10, 0), halign = :left)
end
colgap!(fig.layout, 60)

# h_c labels rotated along their curves. On a log-η axis, H ∝ η gives
# dH/dlog10(η) = H ln 10; the on-screen angle uses the axis size in pixels.
Makie.update_state_before_display!(fig)
for (ax, ηl, H_l, hc) in dif_labels
    w, h = widths(ax.scene.viewport[])
    sx = w / (21.0 - 17.0)            # px per decade of η
    sy = h / 30.0                     # px per km of H
    θ  = atan(H_l * log(10) * sy, sx)
    text!(ax, ηl, H_l; text = L"h_c = %$(Int(hc))\ \mathrm{km}", fontsize = 26,
          color = (:black, 0.8), rotation = θ, align = (:center, :bottom),
          offset = (-6 * sin(θ), 6 * cos(θ)))
end

save("fig/fig_rheology_1sigma.png", fig)
println("Saved  fig/fig_rheology_1sigma.png")
