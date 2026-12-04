using CairoMakie, CSV, DataFrames, Printf

include("asal_v_constrained_common.jl")   # data, V, predictions, tref, x_center_m

# Asal EVE fits without the shared-modulus closure (r = mu_m/mu_L fixed, (a, b) refitted with T = b/V).
# Best fits from reports/asal_eve_ellM_profile.csv (src/checks/asal_eve_ellM_profile.jl, run that first);
# EV best fit from reports/asal_rss_fits.csv. Nothing is refitted here.
#   (a) EP00-DF00 baseline time series, (b) velocity profile at tau = 19 yr,
#   (c) profile chi2 - chi2_EV against mu_m (ell_M = (mu_L/mu_m) H/(1 - nu)).
mkpath("fig")
V    = only(V_cases).V
prof = CSV.read("reports/asal_eve_ellM_profile.csv", DataFrame)
fits = CSV.read("reports/asal_rss_fits.csv", DataFrame)
ev   = only(eachrow(filter(r -> r.model == "EV RSS", fits)))
chi2r_EV = ev.chi2_r
pick(mu) = only(eachrow(filter(r -> isapprox(r.mu_m_GPa, mu; atol = 0.05), prof)))

ts_eve(t, a, b, ell)  = 2 .* get_u_css_maxwell_split.(x0_m, mod.(t, b / V), b, V, a, ell / a) .* 1000
pr_eve(x, a, b, ell)  = get_v_css_maxwell_split.(x_rel(x), mod(t_epoch_profile, b / V), b, V, a, ell / a) .* 1000 .* yr .+
                        V * yr * 1000 / 2

cases = [(mu = 16.0, color = :navy,       style = :solid, lab = "EVE, μ_m = 16 GPa (shared)"),
         (mu = 40.0, color = :teal,       style = :dash,  lab = "EVE, μ_m = 40 GPa"),
         (mu = 70.0, color = :seagreen,   style = :solid, lab = "EVE, μ_m = 70 GPa")]

t_yr_grid = range(0.05, stop = 26.0, length = 400)
t_s_grid  = t_yr_grid .* yr
aT_km     = pick(70.0).a * pick(70.0).b / V / 1e3          # aT of the mu_m = 70 GPa fit (~40 km)
x_grid_km = collect(range(-aT_km, aT_km, length = 1601))
x_grid_m  = x_grid_km .* 1e3

fig = Figure(size = (3000, 1150), fontsize = 34)
ax_a = Axis(fig[1, 1], xlabel = "Year", ylabel = "EP00–DF00 distance change (mm)",
            title = "Vigny et al. (2007), baseline EP00–DF00", limits = (t0_year - 1, 2005, -80, 580))
ax_b = Axis(fig[1, 2], xlabel = "Distance from rift axis (km)", ylabel = "Velocity, Somalia frame (mm yr⁻¹)",
            title = "Vigny et al. (2007), profile, τ = 19 yr", limits = (-aT_km, aT_km, -2, 22))
ax_c = Axis(fig[1, 3], xlabel = "Half-space shear modulus μ_m (GPa)", ylabel = "χ² − χ²_EV",
            title = "Profile over μ_m, (a, b) refitted", xscale = log10, yscale = log10,
            xticks = [3, 10, 16, 40, 70, 160, 500, 1600], yticks = [1, 2, 5, 10, 20, 50, 100, 200],
            limits = (2.5, 2000, 1, 200))

lines!(ax_a, t_yr_grid .+ t0_year, tref(t -> pred_ts_ev(t, ev.p, ev.b, V), t_s_grid),
       color = :purple, linewidth = 3.5, label = @sprintf("EV (χ² = %.1f)", ev.chi2))
lines!(ax_b, x_grid_km, pred_prof_ev(x_grid_m, ev.p, ev.b, V), color = :purple, linewidth = 3.5)
for c in cases
    r = pick(c.mu); ell = r.ell_M_km * 1e3
    lab = @sprintf("%s (χ² = %.1f, τ_R = %.1f yr)", c.lab, r.chi2, r.tau_R_yr)
    lines!(ax_a, t_yr_grid .+ t0_year, tref(t -> ts_eve(t, r.a, r.b, ell), t_s_grid),
           color = c.color, linewidth = 3, linestyle = c.style, label = lab)
    lines!(ax_b, x_grid_km, pr_eve(x_grid_m, r.a, r.b, ell), color = c.color, linewidth = 3, linestyle = c.style)
    scatter!(ax_c, [r.mu_m_GPa], [r.dchi2_EV], color = c.color, markersize = 26, strokewidth = 2, strokecolor = :black)
end
errorbars!(ax_a, obs_year, obs_dL, obs_sig, color = :black)
scatter!(ax_a, obs_year, obs_dL, color = :black, markersize = 12, label = "Vigny et al. (2007)")
axislegend(ax_a, position = :rb, framevisible = true, labelsize = 24)

vlines!(ax_b, [0.0], color = (:gray, 0.6), linestyle = :dot, linewidth = 2)
vlines!(ax_b, [x_center_m / 1000], color = (:black, 0.5), linestyle = :dash, linewidth = 2)
errorbars!(ax_b, prof_x_km, prof_v, prof_sig, color = :black, whiskerwidth = 8)
scatter!(ax_b, prof_x_km, prof_v, color = :black, markersize = 12)

# (c) profile: seismic-like range shaded, one-sided 95 % thresholds raw and scaled by chi2_r(EV)
vspan!(ax_c, [40.0], [70.0], color = (:seagreen, 0.15))
lines!(ax_c, prof.mu_m_GPa, prof.dchi2_EV, color = :black, linewidth = 3)
scatter!(ax_c, prof.mu_m_GPa, prof.dchi2_EV, color = :black, markersize = 10)
hlines!(ax_c, [2.71], color = :gray30, linestyle = :dash, linewidth = 2)
hlines!(ax_c, [2.71 * chi2r_EV], color = :gray30, linestyle = :dot, linewidth = 2)
text!(ax_c, 2.8, 2.71, text = "95 %, raw errors", align = (:left, :bottom), fontsize = 24, color = :gray30)
text!(ax_c, 2.8, 2.71 * chi2r_EV, text = @sprintf("95 %%, errors × √χ²_r (%.1f)", chi2r_EV),
      align = (:left, :bottom), fontsize = 24, color = :gray30)
text!(ax_c, 55.0, 150.0, text = "seismic\nrange", align = (:center, :top), fontsize = 24, color = :seagreen)
text!(ax_c, 1900.0, 1.1, text = "→ EV as μ_m → ∞ (ℓ_M → 0)", align = (:right, :bottom), fontsize = 24)

for (ax, lab) in zip([ax_a, ax_b, ax_c], ["(a)", "(b)", "(c)"])
    text!(ax, 0.02, 0.98, text = lab, space = :relative, align = (:left, :top), fontsize = 40)
end

save("fig/fig_asal_eve_ellM_fit.png", fig, px_per_unit = 2)
println("fig/fig_asal_eve_ellM_fit.png saved")
