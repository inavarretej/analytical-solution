# Interior velocity of the incompressible EVE half-space as a single k-integral (get_v?_*_interior in
# maxwell.jl) against the theta convolution of src/halfspace.jl, component by component and with signs.
# The reference is uncapped and split at the axis crossing, with the split surface velocity.
# Run with:  julia -t auto --project=. src/checks/eve_interior_kform_check.jl
using QuadGK, SpecialFunctions, Printf
include("../models/viscous.jl")
include("../models/maxwell.jl")
include("../parameters.jl")

const b_ = 0.662
const T_ = 5 * tau_R
const Vp = b_ / T_

function theta_ref(x, z, V)
    pts = sort(unique([-pi / 2, atan(x / z), pi / 2]))
    vx = sum(quadgk(t -> (2 / pi) * sin(t)^2 * V(x - z * tan(t)), pts[i], pts[i + 1]; rtol = 1e-6, atol = 1e-16, maxevals = 3000)[1] for i in 1:length(pts) - 1)
    vz = sum(quadgk(t -> (2 / pi) * sin(t) * cos(t) * V(x - z * tan(t)), pts[i], pts[i + 1]; rtol = 1e-6, atol = 1e-16, maxevals = 3000)[1] for i in 1:length(pts) - 1)
    vx, vz
end

n_fail = Threads.Atomic{Int}(0)
function report(name, a, b; tol = 2e-3, floor_abs = 1e-3)
    # Relative to the larger component scale, so a component near zero does not fail on rounding
    d = abs(a - b) / max(abs(b), floor_abs)
    pass = d < tol && (sign(a) == sign(b) || abs(b) < floor_abs)
    pass || Threads.atomic_add!(n_fail, 1)
    @printf("[%s] %-46s k-form %+.6e  theta %+.6e  rel %.1e\n", pass ? "PASS" : "FAIL", name, a, b, d)
end

cases = [(2e4, 5e4), (3e3, 2e3), (-2e4, 5e4), (1e3, 5e3), (100.0, 42.0), (2e5, 1.26e3), (5e4, 1e5)]
println("== STEP, in units of b/tau_R")
nd = tau_R / b_
for m in (1e-4, 0.25, 2.0), (x, z) in cases
    τ = m * tau_R
    rx, rz = theta_ref(x, z, xp -> get_v_relax_split(xp, τ, b_, a_nom, tau_R))
    report(@sprintf("v_x t=%.0e tau_R (%.0f, %.0f)", m, x, z), get_vx_relax_interior(x, z, τ, b_, a_nom, tau_R) * nd, rx * nd)
    report(@sprintf("v_z t=%.0e tau_R (%.0f, %.0f)", m, x, z), get_vz_relax_interior(x, z, τ, b_, a_nom, tau_R) * nd, rz * nd)
end
println("\n== RSS, T = 5 tau_R, in units of V")
for ph in (2e-5, 0.4, 0.99), (x, z) in cases
    τ = ph * T_
    rx, rz = theta_ref(x, z, xp -> get_v_css_maxwell_split(xp, τ, b_, Vp, a_nom, tau_R))
    report(@sprintf("v_x tau=%.0e T (%.0f, %.0f)", ph, x, z), get_vx_css_maxwell_interior(x, z, τ, b_, Vp, a_nom, tau_R) / Vp, rx / Vp)
    report(@sprintf("v_z tau=%.0e T (%.0f, %.0f)", ph, x, z), get_vz_css_maxwell_interior(x, z, τ, b_, Vp, a_nom, tau_R) / Vp, rz / Vp)
end

println("\n== EV limit: tau_R -> 0 against the closed form with Z = z + a t (independent of the theta integrals)")
function ev_closed(x, z, t)
    Z = z + a_nom * t
    D = x^2 + Z^2
    (b_ * a_nom / pi) * (x / D - 2x * z * Z / D^2), -(b_ * a_nom / pi) * z * (Z^2 - x^2) / D^2
end
for (x, z) in cases
    t = 0.25 * tau_R
    cx, cz = ev_closed(x, z, t)
    tr = 1e-5 * tau_R
    report(@sprintf("v_x EV limit (%.0f, %.0f)", x, z), get_vx_relax_interior(x, z, t, b_, a_nom, tr) * nd, cx * nd; tol = 2e-3)
    report(@sprintf("v_z EV limit (%.0f, %.0f)", x, z), get_vz_relax_interior(x, z, t, b_, a_nom, tr) * nd, cz * nd; tol = 2e-3)
end

println("\n== Split STEP surface forms")
for x in (100.0, 3e3, 2e4, 2e5), m in (1e-3, 0.25, 2.0)
    τ = m * tau_R
    report(@sprintf("v surface t=%.0e tau_R x=%.0f", m, x), get_v_relax_split(x, τ, b_, a_nom, tau_R) * nd, get_v_relax(x, τ, b_, a_nom, tau_R) * nd)
    # get_u_viscoelastic truncates at k_tail with epsilon = 1e-4, an absolute error of epsilon/pi ~ 3e-5 b
    du = abs(get_u_relax_split(x, τ, b_, a_nom, tau_R) - get_u_viscoelastic(x, τ, b_, a_nom, tau_R)) / b_
    pass = du < 4e-5
    pass || Threads.atomic_add!(n_fail, 1)
    @printf("[%s] u surface t=%.0e tau_R x=%.0f: |split - truncated|/b = %.1e (< 4e-5)\n", pass ? "PASS" : "FAIL", m, x, du)
end
# Independent of the old form: at early times u = t v(0+), since 1 - exp(-alpha t) ~ alpha t
for x in (100.0, 3e3, 2e4)
    t = 1e-3 * tau_R
    report(@sprintf("u surface -> t v(0+), t=1e-3 tau_R, x=%.0f", x), get_u_relax_split(x, t, b_, a_nom, tau_R) / b_, t * get_v_relax_0plus(x, b_, a_nom, tau_R) / b_; tol = 2e-3, floor_abs = 1e-6)
end
for x in (10.0, 1e3, 2e4)
    report(@sprintf("v surface -> closed form at 0+, x=%.0f", x), get_v_relax_split(x, 1e-7 * tau_R, b_, a_nom, tau_R) * nd, get_v_relax_0plus(x, b_, a_nom, tau_R) * nd; tol = 1e-5)
end

println("\nFAIL count: ", n_fail[])
println("Timing, one point (two components):")
for (x, z) in cases
    t = @elapsed (get_vx_relax_interior(x, z, 1e-4 * tau_R, b_, a_nom, tau_R); get_vz_relax_interior(x, z, 1e-4 * tau_R, b_, a_nom, tau_R))
    @printf("  (%.0f, %.0f): %.2f ms\n", x, z, 1e3 * t)
end
