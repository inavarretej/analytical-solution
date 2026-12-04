using CairoMakie, SpecialFunctions, QuadGK
using LaTeXStrings

include("../models/viscous.jl")
include("../models/maxwell.jl")

# ── Dimensionless units: a = T = b = v_plate = 1 ──────────────────────────────
# x̂ = x/(aT),  τ̂ = τ/T ∈ [0,1),  u normalised by b,  v normalised by b/T
a_d  = 1.0;  T_d = 1.0;  b_d = 1.0;  vp_d = b_d / T_d

x_hat = collect(range(0, 5.0, length = 400))

# The RSS-velocity-vs-phase panel (locked width at aT across tau_hat) was
# dropped: that transition is already shown in Figure~\ref{fig:viscous_halfspace}
# (fig_halfspace_step_cycle.png), so this figure now focuses solely on the
# convergence-with-N-cycles result below.

# Convergence of finite velocity sum to CSS at τ̂ = 0.5.
# Velocity (not displacement) converges: each past dike's velocity decays as 1/t.
τ̂_conv = 0.5

function v_finite_norm(x̂, τ̂, N)
    # v normalised by ω/T (= 1 in dimensionless units)
    sum(get_v_step(x̂, τ̂ + j, b_d, a_d) for j in 0:(N-1))
end

v_css_norm_conv(x̂, τ̂) = get_v_css(x̂, τ̂, b_d, vp_d, a_d)  # already normalised

Ns     = [1, 2, 3, 5, 10, 20, 50]
conv_cols   = [get(cgrad(:viridis), s) for s in range(0.0, 0.68, length = length(Ns))]
conv_labels = ["N = $N" for N in Ns]

# Checks: a long finite sum reproduces the Digamma closed form, and relative
# deficit (v_RSS - v_N)/v_RSS of each plotted N at selected distances.
for x̂ in (0.5, 1.0, 3.0, 5.0)
    vN = v_finite_norm(x̂, τ̂_conv, 10^6)
    vR = v_css_norm_conv(x̂, τ̂_conv)
    println("check x/(aT) = $x̂:  N = 1e6 sum = $(round(vN, sigdigits = 8)),  RSS = $(round(vR, sigdigits = 8))")
end
println("relative deficit (v_RSS - v_N)/v_RSS at tau/T = $τ̂_conv:")
for N in Ns
    defs = [(v_css_norm_conv(x̂, τ̂_conv) - v_finite_norm(x̂, τ̂_conv, N)) / v_css_norm_conv(x̂, τ̂_conv)
            for x̂ in (0.5, 1.0, 3.0, 5.0)]
    println("  N = $N:  x/(aT) = 0.5, 1, 3, 5  ->  ", join(string.(round.(100 .* defs, digits = 1)), " %, "), " %")
end

mkpath("fig")

# ── Figure layout ─────────────────────────────────────────────────────────────
fig2 = Figure(size = (800, 840), fontsize = 30)

ax22 = Axis(fig2[1, 1],
    xlabel = L"x/(aT)",
    ylabel = L"v \cdot T / b",
    yticks = 0:0.1:0.5,
    limits = (0, 5, 0, 0.56))

# Each curve is labelled directly, just above it, at x_lab (curves are nearly
# flat and well separated there), instead of a legend.
x_lab = 4.55
for (N, col, lbl) in zip(Ns, conv_cols, conv_labels)
    v_vals = v_finite_norm.(x_hat, τ̂_conv, N)
    lines!(ax22, x_hat, v_vals, color = col, linewidth = 2.5)
    text!(ax22, x_lab, v_finite_norm(x_lab, τ̂_conv, N); text = lbl, color = col,
          fontsize = 21, align = (:center, :bottom), offset = (0, 8))
end

v_css_vals = v_css_norm_conv.(x_hat, τ̂_conv)
lines!(ax22, x_hat, v_css_vals, color = :black, linewidth = 2.5, linestyle = :dash)
text!(ax22, 2.5, v_css_norm_conv(2.5, τ̂_conv); text = "N → ∞ (RSS)", color = :black,
      fontsize = 21, align = (:center, :bottom), offset = (0, 8))

# Far-field plate velocity reference: v·T/ω → 1/2 as x̂ → ∞ (each flank
# carries half the plate rate; see vault note "Factor-of-2 error in the EV
# RSS velocity formula").
hlines!(ax22, [0.5], color = (:gray, 0.4), linewidth = 1.5, linestyle = :dot)
text!(ax22, 0.6, 0.505; text = L"V/2", fontsize = 24, color = :gray, align = (:right, :bottom))

save("fig/fig_css_behavior.png", fig2)
println("fig/fig_css_behavior.png  saved")