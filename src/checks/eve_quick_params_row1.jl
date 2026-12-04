include("../figures/halfspace_common.jl")

# First rows (t = 1e-4 tau_R) of the EVE STEP and EVE RSS half-space figures with the parameters of
# src/figures/rss_profiles_quick.jl instead of src/parameters.jl:
#   H = 10 km, nu = 0.25, mu = 1.6e10 Pa, E = 2 mu (1 + nu), eta = 1e18 Pa s, b = 1 m, V = 0.18 cm/yr,
#   T = b/V, tau_R = H / (a (1 - nu)) (= eta/mu).
# Surface: get_v_relax_split / get_v_css_maxwell_split (the solution of the quick script) and the
# matching displacements. Interior: eq:maxwell_interior / eq:maxwell_css_interior with plain
# quadgk(0, Inf) in s = kz. Units b/tau_R and H for both rows, as in the quick script.
# Run with:  julia -t auto --project=. src/checks/eve_quick_params_row1.jl
yrq = 3600.0 * 24 * 365
nuq, muq, etaq = 0.25, 1.6e10, 1e18
Eq  = 2 * muq * (1 + nuq)
bq  = 1.0
Vq  = 1.8e-1 / 100 / yrq
aq  = H * Eq / (2 * etaq * (1 - nuq^2))
tRq = H / (aq * (1 - nuq))
Tq  = bq / Vq
lq  = aq * tRq
vnq = tRq / bq
t1q = 1e-4 * tRq
println("a = $(aq) m/s, tau_R = $(round(tRq / yrq, digits = 3)) yr, ell_M = $(round(lq / 1e3, digits = 2)) km, T = $(round(Tq / yrq, digits = 1)) yr = $(round(Tq / tRq, digits = 1)) tau_R, t1 = $(round(t1q / 3600, digits = 2)) h")

alpha_q(k) = aq * k / (1 + lq * k)
w_step(k, tau) = exp(-alpha_q(k) * tau) / (1 + lq * k)
w_rss(k, tau)  = exp(-alpha_q(k) * tau) / -expm1(-alpha_q(k) * Tq) / (1 + lq * k)
vx_in(w, x, z, tau) = (bq * aq / (pi * z)) * quadgk(s -> sin(s * x / z) * (1 - s) * exp(-s) * w(s / z, tau), 0, Inf; rtol = 1e-8)[1]
vz_in(w, x, z, tau) = -(bq * aq / (pi * z)) * quadgk(s -> cos(s * x / z) * s * exp(-s) * w(s / z, tau), 0, Inf; rtol = 1e-8)[1]

struct SurfQ; tau::Float64; rss::Bool; end
(s::SurfQ)(x) = s.rss ? get_v_css_maxwell_split(x, s.tau, bq, Vq, aq, tRq) : get_v_relax_split(x, s.tau, bq, aq, tRq)

for (name, rss) in (("STEP", false), ("RSS", true))
    w = rss ? w_rss : w_step
    println("\n$name, surface v_x / (b/tau_R) at t1:")
    for x in (1.0, 100.0, 1e3, 5e3, 20e3, 300e3)
        println("   x = ", rpad("$(x) m", 11), round(SurfQ(t1q, rss)(x) * vnq, sigdigits = 6))
    end
    Ufun = rss ? (tau -> (x -> get_u_css_maxwell_split(x, tau, bq, Vq, aq, tRq))) : (tau -> (x -> get_u_relax_split(x, tau, bq, aq, tRq)))
    fig = Figure(size = (2000 * 1.5, 430 * 1 + 120), fontsize = 30)
    plot_model_rows!(fig, [t1q], ["0.0001·τ_R"], tau -> SurfQ(tau, rss), Ufun;
        orientation = :vertical, fontsize = 30, interior_panel = :contour, zoom_extent = (10e3, 10e3),
        title = "EVE $name, quick-script parameters (η = 1e18 Pa s, b = 1 m, τ_R = $(round(tRq / yrq, digits = 2)) yr" *
                (rss ? ", T = $(round(Int, Tq / yrq)) yr)" : ")"),
        colorbar_label = "|v| / (b/τ_R)",
        vel_nondim = vnq, vel_symbol = "(b/τ_R)", disp_nondim = 1 / bq, disp_symbol = "b",
        u_lim = 2.0, vel_lim = 2.0, length_scale = H, length_symbol = "H", guide_formula = nothing,
        time_symbol = rss ? "τ" : "t", guide_length_fn = tau -> aq * tau,
        color_min = 0.01, color_max = 1.0, ref_speed = 0.01, colorscale = log10,
        hvx = (x, z, V) -> z == 0 ? V(x) : vx_in(w, x, z, V.tau),
        hvz = (x, z, V) -> z == 0 ? 0.0 : vz_in(w, x, z, V.tau),
        cache_prefix = nothing)
    out = "fig/fig_halfspace_eve_$(lowercase(name))_quickparams_row1.png"
    save(out, fig, px_per_unit = 2)
    println("Saved: $out")
end
