using CSV, DataFrames, Printf, Optim, Dates

include("../figures/asal_v_constrained_common.jl")   # data, V cases, joint_chi2_raw

# Asal EVE: (a, H) map with b minimised at every point, then a free (a, b, H) multi-start.
# Staged and resumable: every H column of the map is written to cache/asal_eve_aH/ as soon as it is
# done, and existing columns are skipped on restart. Exploratory; the paper fit is not touched.
# T = b/V, V_pl = V/2, tau_R = H/(a(1-nu)) (shared modulus), b in [V T_min, 20 m].

outdir = "cache/asal_eve_aH"
mkpath(outdir)
logmsg(s) = (println("[$(Dates.format(now(), "HH:MM:SS"))] ", s); flush(stdout))
logmsg("threads: $(Threads.nthreads())")

V = V_cases[1].V
b_floor = V * T_min_no_repeat
b_max   = 20.0

pts_H(t, a, b, V, tR) = 2 .* get_u_css_maxwell_split.(x0_m, mod.(t, b / V), b, V, a, tR) .* 1000
ppr_H(x, a, b, V, tR) = get_v_css_maxwell_split.(x_rel(x), mod(t_epoch_profile, b / V), b, V, a, tR) .* 1000 .* yr .+ V * yr * 1000 / 2
function chi2_H(a, b, Hx)
    tR = Hx / (a * (1 - nu_L))
    joint_chi2_raw((t, a, b, V) -> pts_H(t, a, b, V, tR), (x, a, b, V) -> ppr_H(x, a, b, V, tR), a, b, V)
end

# ── Stage 1: (a, H) map, b minimised ─────────────────────────────────────────
a_grid = 10 .^ range(-8, -1, length = 141)              # 20 per decade, wider than the 2026-11-02 script
H_grid = 10 .^ range(0, log10(5e4), length = 101)       # 1 m to 50 km
b_scan = 10 .^ range(log10(b_floor), log10(b_max), length = 33)

# Returns min chi2, argmin b, and the number of local minima of the b scan (> 1 flags a second b branch)
function best_b(a, Hx)
    vals = [chi2_H(a, b, Hx) for b in b_scan]
    nloc = count(i -> (i == 1 || vals[i] < vals[i - 1]) && (i == length(vals) || vals[i] < vals[i + 1]), eachindex(vals))
    i = argmin(vals)
    lo, hi = b_scan[max(i - 1, 1)], b_scan[min(i + 1, end)]
    r = optimize(q -> chi2_H(a, 10^q, Hx), log10(lo), log10(hi), Brent(); abs_tol = 1e-4)
    Optim.minimum(r), 10^Optim.minimizer(r), nloc
end

colfile(j) = joinpath(outdir, @sprintf("col_%03d.csv", j))
todo = [j for j in eachindex(H_grid) if !isfile(colfile(j))]
logmsg("stage 1: $(length(todo)) of $(length(H_grid)) H columns to compute")
done = Threads.Atomic{Int}(length(H_grid) - length(todo))
t1 = @elapsed Threads.@threads :dynamic for j in todo
    c = fill(Inf, length(a_grid)); bb = similar(c); nl = zeros(Int, length(a_grid))
    t = @elapsed for i in eachindex(a_grid)
        c[i], bb[i], nl[i] = best_b(a_grid[i], H_grid[j])
    end
    tmp = colfile(j) * ".tmp"
    CSV.write(tmp, DataFrame(j = j, H = H_grid[j], i = eachindex(a_grid), a = a_grid, b = bb, chi2 = c, nloc_b = nl))
    mv(tmp, colfile(j), force = true)
    n = Threads.atomic_add!(done, 1) + 1
    logmsg(@sprintf("col %3d  H = %9.1f m  min chi2 = %9.2f  [%.0f s]  (%d/%d)", j, H_grid[j], minimum(c), t, n, length(H_grid)))
end
logmsg(@sprintf("stage 1 done [%.0f s]", t1))

M = vcat([CSV.read(colfile(j), DataFrame) for j in eachindex(H_grid)]...)
G = fill(Inf, length(a_grid), length(H_grid)); B = similar(G)
for r in eachrow(M)
    G[r.i, r.j] = r.chi2; B[r.i, r.j] = r.b
end
CSV.write(joinpath(outdir, "map_aH.csv"), M)

# Local minima, edges included (Inf padding), so minima on the window border are not lost
P = fill(Inf, size(G) .+ 2); P[2:end-1, 2:end-1] = G
mins = NamedTuple[]
for I in CartesianIndices(G)
    c = G[I]; J = I + CartesianIndex(1, 1)
    all(c < P[J + CartesianIndex(di, dj)] for di in -1:1, dj in -1:1 if (di, dj) != (0, 0)) || continue
    edge = I[1] in (1, size(G, 1)) || I[2] in (1, size(G, 2))
    push!(mins, (a = a_grid[I[1]], H = H_grid[I[2]], b = B[I], chi2 = c, edge = edge))
end
sort!(mins, by = m -> m.chi2)
CSV.write(joinpath(outdir, "map_local_minima.csv"), DataFrame(mins))
logmsg("grid local minima (edges included): $(length(mins))")
for m in mins
    logmsg(@sprintf("  a = %.3e  H = %9.1f m  b = %.3f  chi2 = %.3f  edge = %s", m.a, m.H, m.b, m.chi2, m.edge))
end
nmulti = count(>(1), M.nloc_b)
logmsg("points with more than one local minimum in the b scan: $nmulti of $(nrow(M))")

# ── Stage 2: free (a, b, H) multi-start ──────────────────────────────────────
# Starts: every grid local minimum, plus the column minimum at a set of H values.
fitfile = joinpath(outdir, "fits_abH.csv")
function fit3(q0)
    g(q) = begin
        a, b, Hx = 10^q[1], 10^q[2], 10^q[3]
        (b < b_floor || b > b_max || Hx < 1e-2 || Hx > 1e6) ? 1e12 : chi2_H(a, b, Hx)
    end
    r = optimize(g, q0, NelderMead(), Optim.Options(iterations = 6000))
    q = Optim.minimizer(r)
    (a = 10^q[1], b = 10^q[2], H = 10^q[3], chi2 = Optim.minimum(r), converged = Optim.converged(r))
end
starts = [(m.a, m.b, m.H, "grid min") for m in mins]
for j in round.(Int, range(1, length(H_grid), length = 11))
    i = argmin(G[:, j]); push!(starts, (a_grid[i], B[i, j], H_grid[j], "column min"))
end
done_k = isfile(fitfile) ? Set(CSV.read(fitfile, DataFrame).k) : Set{Int}()
todo_k = [k for k in eachindex(starts) if !(k in done_k)]
logmsg("stage 2: $(length(todo_k)) of $(length(starts)) starts to run")
lk = ReentrantLock()
Threads.@threads :dynamic for k in todo_k
    a0, b0, H0, src = starts[k]
    t = @elapsed f = fit3([log10(a0), log10(b0), log10(H0)])
    lock(lk) do
        CSV.write(fitfile, DataFrame(k = k, source = src, a0 = a0, b0 = b0, H0 = H0, a = f.a, b = f.b, H = f.H,
                                     tau_R_yr = f.H / (f.a * (1 - nu_L)) / yr, chi2 = f.chi2, converged = f.converged),
                  append = isfile(fitfile))
        logmsg(@sprintf("fit %2d (%s, H0 = %.0f m): a = %.3e  b = %.4f  H = %.2f m  chi2 = %.3f  [%.0f s]", k, src, H0, f.a, f.b, f.H, f.chi2, t))
    end
end
logmsg("stage 2 done; all results in $outdir")
