include("../figures/halfspace_common.jl")

# EVE STEP, single row (surface profile + interior |v|), computed from the paper's formulas with plain
# QuadGK, no asymptotic subtraction and no calls to src/models/maxwell.jl.
# Same layout and colour scale as fig/fig_halfspace_step_ev_row1.png.
# Run with:  julia -t auto --project=. src/checks/eve_step_row1_plain.jl
const t1 = 1e-3 * tau_R
const l  = a_nom * tau_R                         # Maxwell length ell_M
vn = tau_R / b_nom                               # velocity unit b/tau_R

# ── 1. The EVE STEP solution, one wavenumber k at a time ─────────────────────────────────────────────
# Fourier amplitude after the step b at t = 0 (paper eq:maxwell_fourier_sol, initial condition eq:IC):
#     u_hat(k, t) = (i b / k) exp(-alpha(k) t),     alpha(k) = a k / (1 + ell_M k)        (eq:alpha_k)
# In real space every quantity is  int_0^inf  A(k, t) sin(kx) dk  with a real amplitude A:
#   velocity      v = du/dt:     A_v(k, t) = (b/pi) (alpha/k) exp(-alpha t) = (b a/pi) exp(-alpha t) / (1 + ell_M k)
#   displacement since the intrusion, u(t) - u(0+):  A_u(k, t) = (b/pi) (1 - exp(-alpha t)) / k
alpha(k)     = a_nom * k / (1 + l * k)
A_v(k, t)    = (b_nom * a_nom / pi) * exp(a_nom* t/(1 + l * k)) / (1 + l * k)
A_u(k, t)    = (b_nom / pi) * -expm1(-alpha(k) * t) / k

# ── 2. Surface, z = 0 (eq:maxwell_vel and eq:maxwell_step) ──────────────────────────────────────────
#     v(x, t) = int_0^inf A_v(k, t) sin(kx) dk
# A_v decays only as 1/k, so quadgk(f, 0, Inf) does not converge here (error estimate ~ the value).
# The same integrand is integrated half-period by half-period (zeros of sin kx) up to K = 1e4/|x|;
# converged to ~4 digits (src/checks/eve_step_direct_integral_check.jl).
function halfperiods(f, x; K = 1e5 / abs(x))
    h = pi / abs(x); n = floor(Int, K / h); s = 0.0
    for i in 0:n-1
        s += quadgk(f, i * h, (i + 1) * h; rtol = 1e-10)[1]
    end
    return s + quadgk(f, n * h, K; rtol = 1e-10)[1]
end
v_surface(x, t) = x == 0 ? 0.0 : halfperiods(k -> A_v(k, t) * sin(k * x), x)
u_surface(x, t) = x == 0 ? 0.0 : halfperiods(k -> A_u(k, t) * sin(k * x), x)

# ── 3. Interior, z > 0 (eq:maxwell_interior) ────────────────────────────────────────────────────────
# Each wavenumber of the surface velocity goes into the incompressible half-space with the Stokes kernel
# (1 - kz) e^{-kz} for v_x and -kz e^{-kz} (with cos kx) for v_z:
#     v_x(x, z, t) =  int_0^inf A_v(k, t) sin(kx) (1 - kz) e^{-kz} dk
#     v_z(x, z, t) = -int_0^inf A_v(k, t) cos(kx)  kz      e^{-kz} dk
# e^{-kz} makes these absolutely convergent: plain quadgk(f, 0, Inf). They are evaluated in s = kz
# (k = s/z, dk = ds/z), the same integral: in k, quadgk's map of [0, Inf) first samples k ~ 1e-3 m^-1,
# where e^{-kz} underflows for z >~ 150 km, and it returned exactly 0 there.
vx_interior(x, z, t) =  quadgk(s -> A_v(s / z, t) * sin(s * x / z) * (1 - s) * exp(-s), 0, Inf; rtol = 1e-8)[1] / z
vz_interior(x, z, t) = -quadgk(s -> A_v(s / z, t) * cos(s * x / z) * s * exp(-s),       0, Inf; rtol = 1e-8)[1] / z

# ── 4. Checks ────────────────────────────────────────────────────────────────────────────────────────
println("Interior vs k-form of the paper figure (get_v?_relax_interior), |v| / (b/tau_R) and rel. diff:")
for (x, z) in ((25.0, 21.0), (100.0, 42.0), (3e3, 2e3), (20e3, 50e3), (200e3, 1.26e3), (300e3, 1.25e3), (10e3, 200e3), (300e3, 300e3))
    p = hypot(vx_interior(x, z, t1), vz_interior(x, z, t1))
    q = hypot(get_vx_relax_interior(x, z, t1, b_nom, a_nom, tau_R), get_vz_relax_interior(x, z, t1, b_nom, a_nom, tau_R))
    println("   (", rpad("$(x), $(z)", 18), ") ", rpad(round(p * vn, sigdigits = 6), 12), rpad(round(q * vn, sigdigits = 6), 12), round(abs(p - q) / q, sigdigits = 2))
end
println("Surface v_x / (b/tau_R) at t = $(t1 / tau_R) tau_R:")
for x in (1.0, 100.0, 750.0, 5e3, 20e3, 300e3)
    println("   x = ", rpad("$(round(x, sigdigits = 4)) m", 12), round(v_surface(x, t1) * vn, sigdigits = 6))
end

# ── 5. Figure ────────────────────────────────────────────────────────────────────────────────────────
# plot_model_rows! (halfspace_common.jl) calls make_V(t) to get the surface velocity as a function of x,
# and then hvx(x, z, V) / hvz(x, z, V) with that same object for the interior. The interior needs t,
# so the surface velocity is passed as a small object that carries t. No physics in it.
struct SurfaceVelocity; t::Float64; end
(V::SurfaceVelocity)(x) = v_surface(x, V.t)

fig = Figure(size = (2000 * 1.5, 430 * 1 + 120), fontsize = 30)
plot_model_rows!(fig, [t1], ["$(t1 / tau_R)·τ_R"], t -> SurfaceVelocity(t), t -> (x -> u_surface(x, t));
    orientation = :vertical, fontsize = 30, interior_panel = :contour, zoom_extent = (10e3, 10e3),
    title = "EVE STEP model, first row only (t = $(t1 / tau_R) τ_R, plain QuadGK)", colorbar_label = "|v| / (b/τ_R)",
    vel_nondim = vn, vel_symbol = "(b/τ_R)", disp_nondim = 1 / b_nom, disp_symbol = "b",
    u_lim = 2.0, vel_lim = 2.0, length_scale = H, length_symbol = "H", guide_formula = nothing, time_symbol = "t",
    color_min = 0.01, color_max = 1.0, ref_speed = 0.01, colorscale = log10,
    hvx = (x, z, V) -> z == 0 ? V(x) : vx_interior(x, z, V.t),
    hvz = (x, z, V) -> z == 0 ? 0.0 : vz_interior(x, z, V.t),
    cache_prefix = nothing)
display(fig)
save("fig/fig_halfspace_step_eve_row1_plain.png", fig, px_per_unit = 2)
println("Saved: fig/fig_halfspace_step_eve_row1_plain.png")
