# EVE STEP vs EVE RSS just after an intrusion (t = tau = 1e-4 tau_R), parameters of the paper figures
# (src/parameters.jl, b = 0.662 m, T = 5 tau_R). The STEP figure plots v in b/tau_R and x in H; the RSS
# figure plots v in V = b/T and x in aT. Here both surface profiles are put in the same units.
# Run with:  julia --project=. src/checks/eve_step_vs_rss_jump.jl
using CairoMakie, QuadGK, SpecialFunctions, Printf
include(joinpath(@__DIR__, "..", "models", "viscous.jl")); include(joinpath(@__DIR__, "..", "models", "maxwell.jl"))
include(joinpath(@__DIR__, "..", "parameters.jl"))
b = 0.662; T = 5 * tau_R; Vp = b / T; t = 1e-4 * tau_R; l = a_nom * tau_R
G = exp(-t / tau_R) / -expm1(-T / tau_R)
@printf("1 b/tau_R = %.4f V;  a T = %.2f km;  sum over past events 1/(1 - e^{-T/tau_R}) = %.5f\n", T / tau_R, a_nom * T / 1e3, 1 / -expm1(-T / tau_R))
@printf("Axis jump: STEP b e^{-t/tau_R}/(2 tau_R) = %.4f b/tau_R = %.4f V;  RSS b G_inf/(2 tau_R) = %.4f b/tau_R = %.4f V\n",
        exp(-t / tau_R) / 2, exp(-t / tau_R) / 2 * T / tau_R, G / 2, G / 2 * T / tau_R)
println("Surface v_x:        STEP (b/tau_R)  RSS (b/tau_R)    STEP (V)   RSS (V)")
xs = (1.0, 100.0, 1e3, 5e3, 20e3, 66.7e3, 300e3)
for x in xs
    s = get_v_relax_split(x, t, b, a_nom, tau_R) * tau_R / b
    r = get_v_css_maxwell_split(x, t, b, Vp, a_nom, tau_R) * tau_R / b
    @printf("   x = %9.1f m   %10.4f   %10.4f      %8.4f  %8.4f\n", x, s, r, s * T / tau_R, r * T / tau_R)
end
x = collect(range(-300e3, 300e3, length = 1201)); x = x[x .!= 0]
vs = get_v_relax_split.(x, t, b, a_nom, tau_R) .* (tau_R / b)
vr = get_v_css_maxwell_split.(x, t, b, Vp, a_nom, tau_R) .* (tau_R / b)
fig = Figure(size = (1600, 700), fontsize = 24)
ax1 = Axis(fig[1, 1], xlabel = "x / H", ylabel = "v_x / (b/τ_R)", title = "same units: b/τ_R (as the STEP figure)")
lines!(ax1, x ./ H, vs, color = :navy, linewidth = 4, label = "EVE STEP, t = 1e-4 τ_R")
lines!(ax1, x ./ H, vr, color = :darkorange, linewidth = 3, linestyle = :dash, label = "EVE RSS, τ = 1e-4 τ_R")
axislegend(ax1, position = :lt)
ax2 = Axis(fig[1, 2], xlabel = "x / aT", ylabel = "v_x / V", title = "same units: V = b/T (as the RSS figure)")
lines!(ax2, x ./ (a_nom * T), vs .* (T / tau_R), color = :navy, linewidth = 4)
lines!(ax2, x ./ (a_nom * T), vr .* (T / tau_R), color = :darkorange, linewidth = 3, linestyle = :dash)
save("fig/fig_eve_step_vs_rss_jump.png", fig, px_per_unit = 2)
println("Saved: fig/fig_eve_step_vs_rss_jump.png")
