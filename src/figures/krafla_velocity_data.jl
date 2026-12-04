using CairoMakie, CSV, DataFrames, Printf, Statistics

mkpath("fig")

# Fig. 1 of the paper: Krafla post-rifting GPS profiles converted to average
# velocities (displacement / survey interval). No model curves.
#
# Far-field reference: the rift axis is x = 0 in both studies (distance normal
# to the Krafla volcanic system). V0 is the velocity at the axis. In (a) it is
# the zero of Foulger et al. (1992), V0 = 0. In (b) the zero is arbitrary, so
# V0 is linearly interpolated between the two stations that bracket x = 0.
# The plates diverge
# at V = 18 mm/yr (NUVEL-1A, DeMets et al., 1994), the same V as in T = b/V;
# a symmetric opening moves each flank at V/2 relative to the axis, so the
# far-field references are V0 - V/2 (west) and V0 + V/2 (east).

foulger = CSV.read("data/extracted_data.csv", DataFrame)   # cm, Foulger et al. (1992), 1987-1990
hofton  = CSV.read("data/hofton.csv", DataFrame)           # cm, Hofton & Foulger (1996), Fig. 5, 1987-1992

V_plate = 18.0    # mm/yr, full spreading rate (NUVEL-1A)
x_axis  = 0.0     # km, rift axis (Krafla volcanic system)

to_velocity(d, dt) = sort(DataFrame(X = d.X, V = d.Y ./ dt .* 10, SD = d.SD ./ dt .* 10), :X)   # cm -> mm/yr
vf = to_velocity(foulger, 3.0)
vh = to_velocity(hofton, 5.0)

# Linear interpolation of the velocity (and its 1-sigma) at the rift axis.
function axis_velocity(v; x0 = x_axis)
    i = findlast(v.X .<= x0)
    x1, x2 = v.X[i], v.X[i + 1]
    w = (x0 - x1) / (x2 - x1)
    V0 = (1 - w) * v.V[i] + w * v.V[i + 1]
    s0 = sqrt(((1 - w) * v.SD[i])^2 + (w * v.SD[i + 1])^2)
    return V0, s0, (x1, x2)
end

V0_foulger = 0.0                     # zero of the original study, at the axis
V0_hofton, s0_h, (x1_h, x2_h) = axis_velocity(vh)

@printf("Foulger et al. (1992): V0 = 0 (zero of the original study); far-field refs %.1f / %.1f mm/yr\n",
    V0_foulger - V_plate / 2, V0_foulger + V_plate / 2)
@printf("Hofton & Foulger (1996): V0 = %.1f ± %.1f mm/yr (interpolated between %.2f and %.2f km); far-field refs %.1f / %.1f mm/yr\n",
    V0_hofton, s0_h, x1_h, x2_h, V0_hofton - V_plate / 2, V0_hofton + V_plate / 2)

fig = Figure(size = (2600, 1000), fontsize = 40)

# Zones (2026-11-10): middle band V0 ± V/2 shaded; two more lines at the minimum
# and maximum observed velocity, with the zones between them and the band shaded
# in another colour. In the EV RSS with periodic intrusions, the summed velocity
# of all intrusions except the latest stays within [0, V/2] of V0 on each flank
# (checked numerically, max 0.998 V/2), so a station outside the band on its own
# flank needs the transient of the latest intrusion.
const XLIM = (-180, 180)

function velocity_panel!(pos, title, v, V0; ylabel = "Velocity (mm/yr)")
    ax = Axis(pos, xlabel = "Distance from Krafla volcanic system (km)", ylabel = ylabel,
              title = title, limits = (XLIM..., -30, 50))
    lo, hi = V0 - V_plate / 2, V0 + V_plate / 2
    vmin, vmax = minimum(v.V), maximum(v.V)
    xs = [XLIM[1], XLIM[2]]
    band!(ax, xs, [vmin, vmin], [lo, lo], color = (:darkorange, 0.15))
    band!(ax, xs, [hi, hi], [vmax, vmax], color = (:darkorange, 0.15))
    band!(ax, xs, [lo, lo], [hi, hi], color = (:royalblue, 0.15))
    hlines!(ax, [vmin, vmax], color = :darkorange, linestyle = :dot, linewidth = 3,
            label = "Minimum and maximum observed velocity")
    hlines!(ax, [lo, hi], color = :royalblue, linestyle = :dash, linewidth = 3,
            label = "Axis velocity V₀ ± V/2 (V = 18 mm/yr)")
    errorbars!(ax, v.X, v.V, v.SD, color = :black)
    scatter!(ax, v.X, v.V, color = :black, markersize = 12, label = "GPS data")
    scatter!(ax, [x_axis], [V0], color = :royalblue, marker = :diamond, markersize = 26,
             strokecolor = :black, strokewidth = 1.5, label = "V₀ at rift axis")
    axislegend(ax, position = :rb, framevisible = true, labelsize = 30)
    ax
end

ax_a = velocity_panel!(fig[1, 1], "Foulger et al. (1992), 1987–1990", vf, V0_foulger)
ax_b = velocity_panel!(fig[1, 2], "Hofton & Foulger (1996), 1987–1992", vh, V0_hofton; ylabel = "")
linkyaxes!(ax_a, ax_b)

for (ax, lab) in zip((ax_a, ax_b), ("(a)", "(b)"))
    text!(ax, 0.02, 0.98, text = lab, space = :relative, align = (:left, :top), fontsize = 44)
end

save("fig/fig_krafla_velocity_data.png", fig, px_per_unit = 2)
println("fig/fig_krafla_velocity_data.png saved")
