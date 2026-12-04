include("../figures/halfspace_common.jl")

# EVE STEP, first row only (t = 1e-4 tau_R): recompute from scratch (no cache), check the values by
# independent routes, and plot the single row (profile + dense interior + zoom) for approval before
# the full grid of halfspace_maxwell_kform.jl is regenerated.
# Run with:  julia -t auto --project=. src/checks/eve_step_row1_check.jl
struct StepV; tau::Float64; end
(s::StepV)(x) = get_v_relax_split(x, s.tau, b_nom, a_nom, tau_R)
const t1 = 1e-4 * tau_R
const l = a_nom * tau_R                         # Maxwell length ell_M
vn = tau_R / b_nom                              # velocity unit b/tau_R
println("H = $(H/1e3) km, a = $(a_nom) m/s, tau_R = $(round(tau_R/yr, digits=3)) yr, ell_M = $(round(l/1e3, digits=3)) km, a t1 = $(round(a_nom*t1, digits=3)) m")

# ── 1. Surface velocity: split form at t1 vs closed form at 0+ vs direct (unsplit) integral ──
println("\n1. Surface v_x / (b/tau_R):  split(t1)   closed 0+   direct(t1)   analytic plateau b/(2tau_R) e^{-t/tau_R} = $(round(0.5*exp(-1e-4), digits=6))")
for x in (1.0, 10.0, 100.0, 750.0, 1e3, 5e3, 20e3, 100e3, 300e3)
    vs = get_v_relax_split(x, t1, b_nom, a_nom, tau_R) * vn
    v0 = get_v_relax_0plus(x, b_nom, a_nom, tau_R) * vn
    vd = x >= 100 ? get_v_relax(x, t1, b_nom, a_nom, tau_R) * vn : NaN
    println("   x = ", rpad("$(x) m", 10), rpad(round(vs, sigdigits = 6), 12), rpad(round(v0, sigdigits = 6), 12), round(vd, sigdigits = 6))
end

# ── 2. Interior: k-integral at t1 vs theta convolution of the closed 0+ surface velocity ──
V0(x) = get_v_relax_0plus(x, b_nom, a_nom, tau_R)
println("\n2. Interior (x, z): k-form(t1) vs theta-convolution of 0+ surface, |v| / (b/tau_R) and rel. diff")
for (x, z) in ((25.0, 21.0), (100.0, 42.0), (750.0, 625.0), (3e3, 2e3), (1e3, 5e3), (20e3, 50e3), (200e3, 1.26e3))
    vxk = get_vx_relax_interior(x, z, t1, b_nom, a_nom, tau_R); vzk = get_vz_relax_interior(x, z, t1, b_nom, a_nom, tau_R)
    vxt = halfspace_vx(x, z, V0); vzt = halfspace_vz(x, z, V0)
    sk, st = hypot(vxk, vzk) * vn, hypot(vxt, vzt) * vn
    println("   (", rpad("$(x), $(z)", 16), ")  vx ", rpad(round(vxk*vn, sigdigits = 5), 11), rpad(round(vxt*vn, sigdigits = 5), 11),
            " vz ", rpad(round(vzk*vn, sigdigits = 5), 11), rpad(round(vzt*vn, sigdigits = 5), 11), " |v| rel diff ", round(abs(sk - st) / st, sigdigits = 2))
end

# ── 3. Analytic limit under the axis: v_z(0, z -> 0+) = -(b/(pi tau_R)) ──
println("\n3. v_z(x = 0, z) / (b/tau_R)  (limit z -> 0+: -1/pi = $(round(-1/pi, digits = 5)))")
for z in (1.0, 10.0, 100.0, 1e3, 1e4)
    println("   z = ", rpad("$(z) m", 10), round(get_vz_relax_interior(0.0, z, t1, b_nom, a_nom, tau_R) * vn, sigdigits = 6))
end

# ── 4. The single row, computed fresh (cache_prefix = nothing) ──
fig = Figure(size = (2000 * 1.5, 430 * 1 + 120), fontsize = 30)
plot_model_rows!(fig, [t1], ["0.0001·τ_R"], tau -> StepV(tau), tau -> (x -> get_u_relax_split(x, tau, b_nom, a_nom, tau_R));
    orientation = :vertical, fontsize = 30, interior_panel = :contour, zoom_extent = (10e3, 10e3),
    title = "EVE STEP model, first row only (recomputed)", colorbar_label = "|v| / (b/τ_R)",
    vel_nondim = vn, vel_symbol = "(b/τ_R)", disp_nondim = 1 / b_nom, disp_symbol = "b",
    u_lim = 2.0, vel_lim = 2.0, length_scale = H, length_symbol = "H", guide_formula = nothing, time_symbol = "t",
    color_min = 0.01, color_max = 1.0, ref_speed = 0.01, colorscale = log10,
    hvx = (x, z, V) -> z == 0 ? V(x) : get_vx_relax_interior(x, z, V.tau, b_nom, a_nom, tau_R),
    hvz = (x, z, V) -> z == 0 ? 0.0 : get_vz_relax_interior(x, z, V.tau, b_nom, a_nom, tau_R),
    cache_prefix = nothing)
save("fig/fig_halfspace_step_maxwell_kform_row1.png", fig, px_per_unit = 2)
println("Saved: fig/fig_halfspace_step_maxwell_kform_row1.png")
