include("../figures/halfspace_common.jl")

# EV STEP, single row at the same time as the EVE preview (t = 1e-4 tau_R), same layout, for a direct
# comparison with fig/fig_halfspace_step_maxwell_kform_row1.png.
# Interior in closed form: the EV surface mode is exp(-a k t), the half-space kernel (1 - kz) e^{-kz}
# and kz e^{-kz}; with Z = z + a t,
#   int_0^inf sin(kx) e^{-kZ} dk = x / (x^2 + Z^2),   int_0^inf k sin(kx) e^{-kZ} dk = 2xZ / (x^2 + Z^2)^2,
#   int_0^inf k cos(kx) e^{-kZ} dk = (Z^2 - x^2) / (x^2 + Z^2)^2,
# so  v_x = (ba/pi) [x/(x^2+Z^2) - 2xzZ/(x^2+Z^2)^2],   v_z = -(ba/pi) z (Z^2 - x^2)/(x^2+Z^2)^2.
# At z = 0 this is get_v_step. Checked below against the theta convolution of the paper's EV figure.
# Run with:  julia -t auto --project=. src/checks/ev_step_row1_check.jl
const t1 = 1e-4 * tau_R
vn = tau_R / b_nom
struct EVStep; tau::Float64; end
(s::EVStep)(x) = get_v_step(x, s.tau, b_nom, a_nom)
function ev_vx(x, z, tau)
    Z = z + a_nom * tau; r2 = x^2 + Z^2
    return (b_nom * a_nom / pi) * (x / r2 - 2 * x * z * Z / r2^2)
end
ev_vz(x, z, tau) = (Z = z + a_nom * tau; -(b_nom * a_nom / pi) * z * (Z^2 - x^2) / (x^2 + Z^2)^2)

println("a t = $(round(a_nom * t1, digits = 3)) m,  velocities in b/tau_R")
println("\nClosed form vs theta convolution (halfspace_vx/vz of the EV figure):")
for (x, z) in ((25.0, 21.0), (100.0, 42.0), (750.0, 625.0), (3e3, 2e3), (1e3, 5e3), (20e3, 50e3), (200e3, 1.26e3))
    cx, cz = ev_vx(x, z, t1) * vn, ev_vz(x, z, t1) * vn
    V = x -> get_v_step(x, t1, b_nom, a_nom)
    tx, tz = halfspace_vx(x, z, V) * vn, halfspace_vz(x, z, V) * vn
    println("   (", rpad("$(x), $(z)", 16), ")  vx ", rpad(round(cx, sigdigits = 6), 12), rpad(round(tx, sigdigits = 6), 12),
            " vz ", rpad(round(cz, sigdigits = 6), 12), rpad(round(tz, sigdigits = 6), 12),
            " |v| rel diff ", round(abs(hypot(cx, cz) - hypot(tx, tz)) / hypot(cx, cz), sigdigits = 2))
end
println("\nSurface peak b/(2 pi t) at x = a t: ", round(get_v_step(a_nom * t1, t1, b_nom, a_nom) * vn, sigdigits = 6),
        "  (analytic ", round(tau_R / (2pi * t1), sigdigits = 6), ")")

fig = Figure(size = (2000 * 1.5, 430 * 1 + 120), fontsize = 30)
plot_model_rows!(fig, [t1], ["0.0001·τ_R"], tau -> EVStep(tau), tau -> (x -> get_u_step(x, tau, b_nom, a_nom));
    orientation = :vertical, fontsize = 30, interior_panel = :contour, zoom_extent = (10e3, 10e3),
    title = "EV STEP model, first row only (t = 1e-4 τ_R, closed-form interior)", colorbar_label = "|v| / (b/τ_R)",
    vel_nondim = vn, vel_symbol = "(b/τ_R)", disp_nondim = 1 / b_nom, disp_symbol = "b",
    u_lim = 2.0, vel_lim = 2.0, length_scale = H, length_symbol = "H", guide_formula = nothing, time_symbol = "t",
    color_min = 0.01, color_max = 1.0, ref_speed = 0.01, colorscale = log10,
    hvx = (x, z, V) -> z == 0 ? V(x) : ev_vx(x, z, V.tau),
    hvz = (x, z, V) -> z == 0 ? 0.0 : ev_vz(x, z, V.tau),
    cache_prefix = nothing)
save("fig/fig_halfspace_step_ev_row1.png", fig, px_per_unit = 2)
println("Saved: fig/fig_halfspace_step_ev_row1.png")
