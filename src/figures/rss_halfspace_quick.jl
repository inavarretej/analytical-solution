using CairoMakie, Printf, QuadGK

# Quick look, half-space version of rss_profiles_quick.jl: EVE RSS at one phase tau since the last intrusion.
#   Surface: u_eve, v_eve from get_u_css_maxwell_split / get_v_css_maxwell_split (src/models/maxwell.jl),
#            the functions of rss_profiles_quick.jl; EV RSS velocity get_v_css (viscous.jl) dashed for reference.
#   Interior: theta convolution of the surface velocity (halfspace_vx / halfspace_vz, src/halfspace.jl),
#            the same kernel as the EV figures. v_eve is computed once on a table of |x| and the
#            convolution reads it by linear interpolation in log|x|; beyond the table v is held at its last value (far field -> V/2).
# Run:  julia -t auto --project=. src/figures/rss_halfspace_quick.jl

# ══ PARAMETERS — edit here (same meaning as in rss_profiles_quick.jl) ═════════
yr = 3600.0 * 24 * 365
V        = 1.8e-1      # cm/yr — plate rate; T = b/V
H        = 10e3        # m     — elastic plate thickness
nu       = 0.25
mu       = 1.6e10      # Pa
E        = nothing     # Pa; `nothing` -> E = 2 mu (1 + nu)
eta_EVE  = 1e18        # Pa s
b_EVE    = 1.00        # m
tauR_EVE = nothing     # yr; `nothing` -> tau_R = H / (a (1 - nu))
t_over_tauR = 0.001    # phase tau since the last intrusion, in units of tau_R

x_span = 300e3         # m — profile and interior from -x_span to x_span
z_max  = 300e3         # m — interior depth
zoom   = 10e3          # m — zoom panel: |x| < zoom, z < zoom
nx, nz = 200, 120      # interior grid (nx even: x = 0 is not sampled)
# ═════════════════════════════════════════════════════════════════════════════

include("../models/viscous.jl")
include("../models/maxwell.jl")
include("../halfspace.jl")

V_si = V / 100 / yr
E    = E === nothing ? 2 * mu * (1 + nu) : E
a    = H * E / (2 * eta_EVE * (1 - nu^2))
tauR = tauR_EVE === nothing ? H / (a * (1 - nu)) : tauR_EVE * yr
t    = t_over_tauR * tauR
T    = b_EVE / V_si
vunit = tauR / b_EVE                       # velocities plotted in b/tau_R
@printf("a = %.3e m/s, tau_R = %.3f yr, ell_M = %.2f km, T = %.1f yr, tau = %.4g yr = %g tau_R\n",
        a, tauR / yr, a * tauR / 1e3, T / yr, t / yr, t_over_tauR)

tmap(f, xs) = (out = similar(xs); Threads.@threads for i in eachindex(xs); out[i] = f(xs[i]); end; out)

# ── Surface ──────────────────────────────────────────────────────────────────
x_m   = collect(range(-x_span, x_span, length = 2000))   # even: x = 0 not sampled
@time u_eve = tmap(x -> get_u_css_maxwell_split(x, t, b_EVE, V_si, a, tauR), x_m)
@time v_eve = tmap(x -> get_v_css_maxwell_split(x, t, b_EVE, V_si, a, tauR), x_m)
v_ev  = get_v_css.(x_m, t, b_EVE, V_si, a)

# ── Table of v_eve(|x|) for the theta convolution (v is odd in x) ────────────
x_tab = 10 .^ range(-2, log10(10 * x_span), length = 2000)
@time v_tab = tmap(x -> get_v_css_maxwell_split(x, t, b_EVE, V_si, a, tauR), x_tab)
function make_interp(xt::Vector{Float64}, vt::Vector{Float64})   # closure over local arrays: type-stable, fast
    return function (x)
        ax = abs(x)
        ax <= xt[1]   && return sign(x) * vt[1]
        ax >= xt[end] && return sign(x) * vt[end]                      # far field: held at last value
        i = searchsortedlast(xt, ax)
        w = (log(ax) - log(xt[i])) / (log(xt[i + 1]) - log(xt[i]))
        return sign(x) * ((1 - w) * vt[i] + w * vt[i + 1])
    end
end
const v_interp = make_interp(x_tab, v_tab)

# ── Interior |v| by the theta convolution ────────────────────────────────────
function speed_grid(xg, zg, v_interp, vunit)
    sp = zeros(length(xg), length(zg))
    Threads.@threads for j in eachindex(zg)
        for i in eachindex(xg)
            z = zg[j]
            sp[i, j] = z == 0 ? abs(v_interp(xg[i])) :
                hypot(halfspace_vx(xg[i], z, v_interp), halfspace_vz(xg[i], z, v_interp))
        end
    end
    return sp .* vunit
end
xg  = collect(range(-x_span, x_span, length = nx)); zg  = collect(range(0, z_max, length = nz))
xgz = collect(range(-zoom, zoom, length = nx));     zgz = collect(range(0, zoom, length = nz))
@time sp  = speed_grid(xg, zg, v_interp, vunit)
@time spz = speed_grid(xgz, zgz, v_interp, vunit)

# Check: theta convolution of the table vs the k-integral interior of maxwell.jl
println("Check, |v| / (b/tau_R): theta(table) vs k-integral")
for (x, z) in ((100.0, 42.0), (3e3, 2e3), (20e3, 50e3), (200e3, 1.26e3))
    p = hypot(halfspace_vx(x, z, v_interp), halfspace_vz(x, z, v_interp))
    q = hypot(get_vx_css_maxwell_interior(x, z, t, b_EVE, V_si, a, tauR), get_vz_css_maxwell_interior(x, z, t, b_EVE, V_si, a, tauR))
    @printf("   (%8.0f m, %8.0f m)   %.5f   %.5f   rel %.1e\n", x, z, p * vunit, q * vunit, abs(p - q) / q)
end
@printf("Surface max |v_eve| on the profile = %.4f b/tau_R (axis limit b G_inf/(2 tau_R) = %.4f)\n",
        maximum(abs.(v_eve)) * vunit, exp(-t_over_tauR) / -expm1(-T / tauR) / 2)

# ── Figure ───────────────────────────────────────────────────────────────────
fig = Figure(size = (2400, 900), fontsize = 24)
Label(fig[0, 1:4], @sprintf("EVE RSS, τ = %g τ_R  (η = %.1e Pa s, b = %.2f m, τ_R = %.2f yr, T = %.0f yr)",
      t_over_tauR, eta_EVE, b_EVE, tauR / yr, T / yr), fontsize = 28)
ax1 = Axis(fig[1, 1], ylabel = "v_x / (b/τ_R)", title = "surface")
lines!(ax1, x_m ./ 1e3, v_ev .* vunit, color = :gray50, linewidth = 2, linestyle = :dash, label = "EV RSS")
lines!(ax1, x_m ./ 1e3, v_eve .* vunit, color = :forestgreen, linewidth = 3, label = "EVE RSS")
axislegend(ax1, position = :rb)
ax1b = Axis(fig[2, 1], xlabel = "x (km)", ylabel = "u_x / b")
lines!(ax1b, x_m ./ 1e3, u_eve ./ b_EVE, color = :darkorange, linewidth = 3)
linkxaxes!(ax1, ax1b); hidexdecorations!(ax1, grid = false)
lev = 10 .^ range(-2, 0, length = 41)
for (k, (x, z, s, ttl)) in enumerate(((xg, zg, sp, "interior"), (xgz, zgz, spz, "zoom")))
    ax = Axis(fig[1:2, k + 1], xlabel = "x (km)", ylabel = "z (km)", yreversed = true, aspect = DataAspect(), title = ttl)
    contourf!(ax, x ./ 1e3, z ./ 1e3, s, levels = lev, colormap = :turbo, colorscale = log10,
              extendlow = :auto, extendhigh = :auto)
end
Colorbar(fig[1:2, 4], limits = (0.01, 1.0), colormap = :turbo, scale = log10, label = "|v| / (b/τ_R)",
         ticks = [0.01, 0.03, 0.1, 0.3, 1.0], tickformat = vs -> string.(vs))
save("fig/fig_rss_halfspace_quick.png", fig, px_per_unit = 2)
println("Saved fig/fig_rss_halfspace_quick.png")
