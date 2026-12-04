# EVE STEP surface velocity (paper eq:maxwell_vel) at t = 1e-4 tau_R by DIRECT quadrature of the full
# integrand, no asymptotic subtraction, written from scratch (does not call src/models/maxwell.jl):
#   v(x,t) = (b a / pi) int_0^inf sin(kx) / (1 + l k) * exp(-a k t / (1 + l k)) dk,   l = a tau_R.
# Two independent ways to handle the conditionally convergent tail:
#   (A) hard cutoff K, increased until the value stops changing (integrated zero to zero of sin(kx));
#   (B) Abel regularisation exp(-eps k), eps -> 0 (each integral absolutely convergent).
# Reference: EV, v = (b/pi) a x / (x^2 + (a t)^2), same a, b, t.
# Run with:  julia --project=. src/checks/eve_step_direct_integral_check.jl
using QuadGK
include(joinpath(@__DIR__, "..", "parameters.jl"))
b = 0.662
t = 1e-4 * tau_R
l = a_nom * tau_R
unit = tau_R / b                                   # velocity in b/tau_R
g(k, x) = sin(k * x) / (1 + l * k) * exp(-a_nom * k * t / (1 + l * k))

# integral of f from 0 to K split at the zeros of sin(kx): each piece is one half-period
function seg_int(f, x, K)
    h = pi / x
    n = floor(Int, K / h)
    s = 0.0
    for i in 0:n-1
        s += quadgk(f, i * h, (i + 1) * h; rtol = 1e-12)[1]
    end
    return s + quadgk(f, n * h, K; rtol = 1e-12)[1]
end
# average of the partial integrals at two consecutive zeros removes the leading tail oscillation
direct(x, K) = (b * a_nom / pi) * seg_int(k -> g(k, x), x, K) * unit
abel(x, eps) = (b * a_nom / pi) * seg_int(k -> g(k, x) * exp(-eps * k), x, 60 / eps) * unit
vEV(x) = (b / pi) * a_nom * x / (x^2 + (a_nom * t)^2) * unit

println("l = a tau_R = $(round(l/1e3, digits = 3)) km,  a t = $(round(a_nom * t, digits = 3)) m,  velocities in b/tau_R")
for x in (1.0, a_nom * t, 10.0, 100.0, 1e3)
    println("\nx = $(round(x, sigdigits = 4)) m     EV reference: $(round(vEV(x), sigdigits = 6))")
    println("  (A) hard cutoff K:")
    for Kx in (1e1, 1e2, 1e3, 1e4)              # K in units of 1/x
        println("      K = ", rpad("$(Kx)/x", 10), round(direct(x, Kx / x), sigdigits = 6))
    end
    println("  (B) Abel exp(-eps k):")
    for ex in (1e-1, 1e-2, 1e-3)                 # eps in units of x
        println("      eps = ", rpad("$(ex)·x", 10), round(abel(x, ex * x), sigdigits = 6))
    end
end
