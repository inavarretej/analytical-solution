using CairoMakie, CSV, DataFrames, Printf, ColorSchemes, LaTeXStrings, Dates, Optim

include("../models/viscous.jl")
include("../models/maxwell.jl")
include("../parameters.jl")   # H, E_L, nu_L

# Krafla, V-constrained RSS (T = b/V, V = 1.8 cm/yr, t0 = 1975): one figure,
# four panels.
#   (a), (b): joint EV, EVE and diffusion RSS fits, Foulger et al. (1992) and
#             Hofton & Foulger (1996) profiles.
#   (c)-(e): whole-grid joint chi^2 maps for EV, EVE and diffusion (landscape_panels.jl).
#
# Best fits and chi^2 grids are read from reports/krafla_rss_fits.csv and
# reports/krafla_rss_grids.jls (src/figures/krafla_rss_fits.jl, run that first); nothing is
# refitted here. The landscape panels show the fine grid of that script (profiled over the
# Hofton offset c), cropped to the 3-sigma region plus a margin. The best fits are also
# written to reports/krafla_v_constrained_combined_params.csv, in the format that
# krafla_foulger_rss_compare.jl and krafla_eve_alt_compare.jl read.
include("rss_fit_common.jl")
include("landscape_panels.jl")
const SITE = "krafla"
mkpath("fig")
mkpath("reports")
println("Julia threads: $(Threads.nthreads())")
sci(x) = @sprintf("%.2e", x)

yr    = 3600.0 * 24 * 365
V_lit = 0.018 / yr   # full opening rate (DeMets et al. 1994); far field ±V/2
T0    = 1975

tau_R_from_a(a) = H / (a * (1 - nu_L))

# ── Data ─────────────────────────────────────────────────────────────────────
foulger = CSV.read("data/extracted_data.csv", DataFrame)
hofton  = CSV.read("data/hofton.csv", DataFrame)
xf, uf, sf = foulger.X .* 1e3, foulger.Y ./ 100, foulger.SD ./ 100
xh, uh, sh = hofton.X  .* 1e3, hofton.Y  ./ 100, hofton.SD  ./ 100
tf = ((1987 - T0) * yr, (1990 - T0) * yr)
th = ((1987 - T0) * yr, (1992 - T0) * yr)

fits  = CSV.read("reports/krafla_rss_fits.csv", DataFrame)
grids = load_rss_grids("krafla")
best(model) = only(eachrow(filter(r -> r.model == model, fits)))

# ── Forward models (same as krafla_css_v_constrained.jl) ─────────────────────
pred_ev(x, ti, tf_, a, b) = diff_css(x, ti, tf_, b, V_lit, a)
pred_dif(x, ti, tf_, kappa, b) = diff_foulger_rss(x, ti, tf_, b, kappa, V_lit)
# EVE uses the converged split form. get_u_css_maxwell_closed at its default
# k_limit_scale = 1 (used by krafla_css_v_constrained.jl) under-truncates the
# k-integral at these T and biases χ² low by ~9 at the old best fit
# (58.5 vs 67.3); the split form agrees with k_limit_scale = 100 to ~0.1 in χ².
pred_eve(x, ti, tf_, a, b) = begin
    tR = tau_R_from_a(a)
    get_u_css_maxwell_split.(x, tf_, b, V_lit, a, tR) .-
    get_u_css_maxwell_split.(x, ti,  b, V_lit, a, tR)
end

const wh = 1 ./ sh .^ 2
function joint_chi2(pred, a, b)
    pf = pred(xf, tf..., a, b)
    ph = pred(xh, th..., a, b)
    c  = sum(wh .* (uh .- ph)) / sum(wh)
    (sum(((uf .- pf) ./ sf) .^ 2) + sum(((uh .- ph .- c) ./ sh) .^ 2), c)
end

# ── Landscapes (saved grids) ─────────────────────────────────────────────────
const DCHI2 = [2.30, 6.17, 11.83]
N = length(xf) + length(xh)
panels = map((("EV", "EV RSS"), ("EVE", "EVE RSS"))) do (name, key)
    g, r = grids[key], best(key)
    a_vec, b_vec, D = crop_to_contour(g.fine_grid, g.chi2)
    (; name, title = key, a_vec, b_vec, D, a_fit = r.p, b_fit = r.b, c_fit = r.c_cm / 100, chi2_fit = r.chi2)
end
CSV.write("reports/krafla_v_constrained_combined_params.csv", DataFrame(
    model = [pn.name for pn in panels], a = [pn.a_fit for pn in panels], b = [pn.b_fit for pn in panels],
    c_hofton = [pn.c_fit for pn in panels], chi2 = [pn.chi2_fit for pn in panels],
    chi2_r = [pn.chi2_fit / (N - 3) for pn in panels],
    T_yr = [pn.b_fit / V_lit / yr for pn in panels],
    tau_R_yr = [pn.name == "EVE" ? tau_R_from_a(pn.a_fit) / yr : NaN for pn in panels]))

# ── Figure ───────────────────────────────────────────────────────────────────
ev, eve = panels
dif = (kappa = best("Diffusion RSS").p, b = best("Diffusion RSS").b, c = best("Diffusion RSS").c_cm / 100)
fig = Figure(size = (3000, 2400), fontsize = 38)
top = fig[1, 1] = GridLayout()
bot = fig[2, 1] = GridLayout()

x_km = range(-180, stop = 180, length = 1000)
x_m  = x_km .* 1e3

function fit_panel!(pos, title, xo, uo, so, ti, tf_, c_ev, c_eve, c_dif, data_label)
    ax = Axis(pos, xlabel = "Distance from Krafla volcanic system (km)",
              ylabel = "Displacement (cm)", limits = (-180, 180, -15, 20), title = title)
    lines!(ax, x_km, (pred_ev(x_m, ti, tf_, ev.a_fit, ev.b_fit) .+ c_ev) .* 100,
           color = :purple, linewidth = 3, label = "EV RSS")
    lines!(ax, x_km, (pred_eve(x_m, ti, tf_, eve.a_fit, eve.b_fit) .+ c_eve) .* 100,
           color = :navy, linewidth = 3, label = "EVE RSS")
    lines!(ax, x_km, (pred_dif(x_m, ti, tf_, dif.kappa, dif.b) .+ c_dif) .* 100,
           color = :darkorange, linewidth = 3, linestyle = :dash, label = "Diffusion RSS")
    errorbars!(ax, xo ./ 1e3, uo .* 100, so .* 100, color = :black)
    scatter!(ax, xo ./ 1e3, uo .* 100, color = :black, markersize = 12, label = data_label)
    axislegend(ax, position = :rb, framevisible = true, labelsize = 30)
    ax
end

ax_a = fit_panel!(top[1, 1], "Foulger et al. (1992), τ = 12–15 yr", xf, uf, sf, tf..., 0.0, 0.0, 0.0,
                  "Foulger et al. (1992)")
ax_b = fit_panel!(top[1, 2], "Hofton & Foulger (1996), τ = 12–17 yr", xh, uh, sh, th..., ev.c_fit, eve.c_fit, dif.c,
                  "Hofton & Foulger (1996)")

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

save("fig/fig_krafla_v_constrained_combined.png", fig, px_per_unit = 2)
println("fig/fig_krafla_v_constrained_combined.png saved")
