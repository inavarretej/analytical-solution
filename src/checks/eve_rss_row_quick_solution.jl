include("../figures/halfspace_common.jl")

# EVE RSS, single row in the half-space layout, built on the same solution and parameters as
# src/figures/rss_profiles_quick.jl:
#   surface velocity / displacement: get_v_css_maxwell_split / get_u_css_maxwell_split (maxwell.jl)
#   parameters: H = 10 km, nu = 0.25, mu = 1.6e10 Pa, E = 2 mu (1 + nu), eta = 1e18 Pa s, b = 1 m,
#               V = 0.18 cm/yr (T = b/V), tau_R = H / (a (1 - nu)), phase tau = 1 yr
# Interior (z > 0): eq:maxwell_css_interior, the surface integrand times (1 - kz) e^{-kz} (v_x) and
# -kz e^{-kz} cos (v_z), with plain quadgk(0, Inf) in s = kz. (The theta convolution of the split
# surface function did not finish 4 points in 10 min, so it is not usable on a 400 x 240 grid.)
# Velocities in b/tau_R, as rss_profiles_quick.jl plots them (its axis label says cm/yr).
# Run with:  julia -t auto --project=. src/checks/eve_rss_row_quick_solution.jl
yrq   = 3600.0 * 24 * 365
Vq    = 1.8e-1 / 100 / yrq
Eq    = 2 * 1.6e10 * (1 + 0.25)
aq    = H * Eq / (2 * 1e18 * (1 - 0.25^2))
tRq   = H / (aq * (1 - 0.25))
bq    = 1.0
Tq    = bq / Vq
lq    = aq * tRq
tau_q = 1.0 * yrq
vnq   = tRq / bq
println("a = $(aq) m/s, tau_R = $(round(tRq / yrq, digits = 3)) yr, ell_M = $(round(lq / 1e3, digits = 2)) km, T = $(round(Tq / yrq, digits = 1)) yr, tau = $(tau_q / yrq) yr = $(round(tau_q / tRq, digits = 3)) tau_R")

alpha_q(k) = aq * k / (1 + lq * k)
struct RSSQuick; tau::Float64; end
(s::RSSQuick)(x) = get_v_css_maxwell_split(x, s.tau, bq, Vq, aq, tRq)
rss_w(k, tau) = exp(-alpha_q(k) * tau) / -expm1(-alpha_q(k) * Tq) / (1 + lq * k)   # surface weight per k
vx_q(x, z, tau) = (bq * aq / (pi * z)) * quadgk(s -> sin(s * x / z) * (1 - s) * exp(-s) * rss_w(s / z, tau), 0, Inf; rtol = 1e-8)[1]
vz_q(x, z, tau) = -(bq * aq / (pi * z)) * quadgk(s -> cos(s * x / z) * s * exp(-s) * rss_w(s / z, tau), 0, Inf; rtol = 1e-8)[1]

println("\nInterior at z = 1 m vs surface (split) at the same x, v_x / (b/tau_R):")
for x in (100.0, 1e3, 5e3, 20e3, 100e3)
    println("   x = ", rpad("$(x) m", 11), rpad(round(vx_q(x, 1.0, tau_q) * vnq, sigdigits = 6), 12), round(RSSQuick(tau_q)(x) * vnq, sigdigits = 6))
end
println("Axis jump b G_inf/(2 tau_R) = ", round(exp(-tau_q / tRq) / -expm1(-Tq / tRq) / 2, sigdigits = 5), " b/tau_R")
println("Interior, plain quadgk vs get_v?_css_maxwell_interior (|v| rel. diff):")
for (x, z) in ((100.0, 42.0), (3e3, 2e3), (20e3, 50e3), (200e3, 1.26e3))
    p = hypot(vx_q(x, z, tau_q), vz_q(x, z, tau_q))
    q = hypot(get_vx_css_maxwell_interior(x, z, tau_q, bq, Vq, aq, tRq), get_vz_css_maxwell_interior(x, z, tau_q, bq, Vq, aq, tRq))
    println("   (", rpad("$(x), $(z)", 16), ") ", rpad(round(p * vnq, sigdigits = 6), 12), rpad(round(q * vnq, sigdigits = 6), 12), round(abs(p - q) / q, sigdigits = 2))
end

fig = Figure(size = (2000 * 1.5, 430 * 1 + 120), fontsize = 30)
plot_model_rows!(fig, [tau_q], ["1 yr = $(round(tau_q / tRq, digits = 2))·τ_R"], tau -> RSSQuick(tau),
    tau -> (x -> get_u_css_maxwell_split(x, tau, bq, Vq, aq, tRq));
    orientation = :vertical, fontsize = 30, interior_panel = :contour, zoom_extent = (10e3, 10e3),
    title = "EVE RSS, solution and parameters of rss_profiles_quick.jl (η = 1e18 Pa s, b = 1 m, T = $(round(Int, Tq / yrq)) yr)",
    colorbar_label = "|v| / (b/τ_R)",
    vel_nondim = vnq, vel_symbol = "(b/τ_R)", disp_nondim = 1 / bq, disp_symbol = "b",
    u_lim = 2.0, vel_lim = 2.0, length_scale = H, length_symbol = "H", guide_formula = nothing, time_symbol = "τ",
    color_min = 0.01, color_max = 1.0, ref_speed = 0.01, colorscale = log10,
    guide_length_fn = tau -> aq * tau,
    hvx = (x, z, V) -> z == 0 ? V(x) : vx_q(x, z, V.tau),
    hvz = (x, z, V) -> z == 0 ? 0.0 : vz_q(x, z, V.tau),
    cache_prefix = nothing)
save("fig/fig_halfspace_eve_rss_quick_row.png", fig, px_per_unit = 2)
println("Saved: fig/fig_halfspace_eve_rss_quick_row.png")
