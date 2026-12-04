using CairoMakie, Printf

# Quick look: EV RSS and EVE RSS surface profiles at a few phases tau since the
# most recent intrusion. Top: displacement u(x, tau). Bottom: velocity v(x, tau).
# EV : get_u_css / get_v_css                        (src/models/viscous.jl)
# EVE: get_u_css_maxwell_split / get_v_css_maxwell_split (src/models/maxwell.jl)
# Run in the VS Code Julia REPL (figure shows in the plot pane). Saving to
# fig/fig_rss_profiles_quick.png is optional: set save_fig = true at the end.

# ══ PARAMETERS — edit here ═══════════════════════════════════════════════════
yr = 3600.0 * 24 * 365

# Shared
V      = 1.8e-1          # cm/yr — plate rate; T = b/V (far-field velocity is V/2 per flank)
H      = 10e3          # m     — elastic plate thickness (sets tau_R from a)
nu     = 0.25          # Poisson ratio of the plate
mu     = 1.6e10        # Pa    — shear modulus (only used when E = nothing)
E      = nothing       # Pa    — Young's modulus; `nothing` -> E = 2 mu (1 + nu). Used when a = nothing

# EV RSS
a_EV   = nothing      # m/s; `nothing` -> a = H E / (2 eta_EV (1 - nu^2))
eta_EV = 1e18       # Pa s (only used when a_EV = nothing)
b_EV   = 1.00          # m

# EVE RSS
a_EVE  = nothing       # m/s; `nothing` -> a = H E / (2 eta_EVE (1 - nu^2))
eta_EVE = 1e18     # Pa s (only used when a_EVE = nothing)
b_EVE  = 1.00          # m
tauR_EVE = nothing     # yr; `nothing` -> tau_R = H / (a_EVE (1 - nu))

# Phases tau since the last intrusion (yr) and x range

n_x    = 1000          # number of x points (EVE is the slow one)
# ═════════════════════════════════════════════════════════════════════════════

include("../models/viscous.jl")
include("../models/maxwell.jl")
    
V_si  = V / 100 / yr
src_E = E === nothing ? "derived, 2 mu (1 + nu)" : "given"
E     = E === nothing ? 2 * mu * (1 + nu) : E
a_from_eta(eta) = H * E / (2 * eta * (1 - nu^2))
src_a_EV   = a_EV  === nothing ? "derived from eta = $(eta_EV) Pa s"  : "given"
src_a_EVE  = a_EVE === nothing ? "derived from eta = $(eta_EVE) Pa s" : "given"
a_EV  = a_EV  === nothing ? a_from_eta(eta_EV)  : a_EV
a_EVE = a_EVE === nothing ? a_from_eta(eta_EVE) : a_EVE
src_tauR = tauR_EVE === nothing ? "derived, H / (a (1 - nu))" : "given"
tauR  = tauR_EVE === nothing ? H / (a_EVE * (1 - nu)) : tauR_EVE * yr

taus   = [0.001(tauR/yr), 0.01(tauR/yr), 0.1(tauR/yr), (tauR/yr) ,5*(tauR/yr)]
T_EV, T_EVE = b_EV / V_si, b_EVE / V_si
@printf("     aT= %.2f km \n ",a_EV*T_EV*1e-3)
x_max  =  round(Integer,  a_EV * T_EV * 1e-3) # km (profile from -x_max to x_max)
@printf("Plate: H = %.1f km, nu = %.3f, mu = %.2e Pa, E = %.2e Pa (%s)\n", H / 1e3, nu, mu, E, src_E)
@printf("EV : a = %.3e m/s (%s), b = %.3f m, T = %.1f yr\n", a_EV, src_a_EV, b_EV, T_EV / yr)
@printf("EVE: a = %.3e m/s (%s), b = %.3f m, T = %.1f yr\n", a_EVE, src_a_EVE, b_EVE, T_EVE / yr)
@printf("     tau_R = %.2f yr (%s)\n", tauR / yr, src_tauR)
@printf("     x_max = %.2f km ",x_max)
for t in taus
    (t * yr >= T_EV || t * yr >= T_EVE) && @warn "tau = $t yr is not inside [0, T) for one of the models"
end

x_km = collect(range(0, x_max, length = n_x))
x_m  = x_km .* 1e3

fig = Figure(size = (1400, 1950), fontsize = 26)
ax_u = Axis(fig[1, 1], ylabel = "Displacement (cm)",
            title = @sprintf("EV RSS (solid) vs EVE RSS (dashed), V = %.2f cm/yr", V))
ax_v = Axis(fig[2, 1], xlabel = "Distance from axis (km)", ylabel = "Velocity EV (cm/yr)", limits=(0,30,nothing,nothing))
ax_eve = Axis(fig[3, 1], xlabel = "Distance from axis (km)", ylabel = "Velocity EVE (cm/yr)", limits=(0,30,nothing,nothing))

linkxaxes!(ax_u, ax_v,ax_eve); hidexdecorations!(ax_u, grid = false); hidexdecorations!(ax_v, grid = false)
colors = Makie.wong_colors()

for (i, t) in enumerate(taus)
    τ, c = t * yr, colors[mod1(i, length(colors))]
    u_ev  = get_u_step.(x_m, τ, b_EV, a_EV)
    v_ev  = get_v_step.(x_m, τ, b_EV, a_EV)
    u_eve = get_u_relax_split.(x_m, τ, b_EVE, a_EVE, tauR)
    v_eve = get_v_relax_split.(x_m, τ, b_EVE, a_EVE, tauR)
    lines!(ax_u, x_km*1e3/(H), 100 .* u_ev,  color = c, linewidth = 3, label = "τ = $(t) yr")
    lines!(ax_u, x_km*1e3/(H), 100 .* u_eve, color = c, linewidth = 3, linestyle = :dash)
    lines!(ax_v, x_km*1e3/(H), (tauR/b_EV) .* v_ev,  color = c, linewidth = 3)
    lines!(ax_eve, x_km*1e3/(H), (tauR/b_EVE) .* v_eve, color = c, linewidth = 3)
end
hlines!(ax_v, [V / 2, -V / 2], color = :gray50, linestyle = :dot)   # far-field V/2 per flank
axislegend(ax_u, position = :rb)

display(fig)

# ── Save (optional) ──────────────────────────────────────────────────────────
save_fig = true
outfile  = "fig/fig_rss_profiles_quick.png"
if save_fig
    mkpath(dirname(outfile))
    save(outfile, fig, px_per_unit = 2)
    println("Saved $outfile")
end
