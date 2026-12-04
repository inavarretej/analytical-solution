# Shared fitting procedure for the RSS fits (krafla_rss_fits.jl, asal_rss_fits.jl), 2026-11-10.
# Every model is fitted the same way, in (p, b) with p = a (EV, EVE) or kappa (diffusion) and
# T = b/V derived:
#   1. wide global grid, log-spaced in p and b, with the physical floor on b masked (NaN);
#   2. interior local minima of the global grid listed (to see whether the minimum is unique);
#   3. Nelder-Mead polish in (log10 p, log10 b) from the global argmin;
#   4. fine grid centred on the best fit, widened until the 3-sigma contour of the
#      chi^2_r-scaled errors (Delta chi^2 = 11.83 chi^2_r) clears every edge but the floor;
#   5. 1-sigma ranges: projection of Delta chi^2 <= 2.30 (raw errors) and
#      Delta chi^2 <= 2.30 chi^2_r (errors scaled by sqrt(chi^2_r)) onto each axis.
# chi2(p, b) must return the joint chi^2 (any offset solved inside) or NaN where masked.
using Optim, Printf, Serialization

const DCHI2_1S, DCHI2_3S = 2.30, 11.83

logrange(lo, hi, n) = 10 .^ range(log10(lo), log10(hi), length = n)

function chi2_grid(chi2, p_vec, b_vec)
    G = Matrix{Float64}(undef, length(p_vec), length(b_vec))
    Threads.@threads for j in eachindex(b_vec)
        for i in eachindex(p_vec)
            G[i, j] = chi2(p_vec[i], b_vec[j])
        end
    end
    G
end

nanmin(G) = minimum(x for x in G if !isnan(x))
nanargmin(G) = argmin(replace(G, NaN => Inf))

# Interior grid points lower than all their (non-NaN) 8 neighbours, with Delta chi^2 < dmax.
function local_minima(G; dmax = 100.0)
    m, out = nanmin(G), Tuple{Int,Int,Float64}[]
    for j in 2:size(G, 2) - 1, i in 2:size(G, 1) - 1
        g = G[i, j]; isnan(g) && continue
        nb = [G[i + di, j + dj] for di in -1:1, dj in -1:1 if !(di == 0 && dj == 0)]
        all(x -> isnan(x) || g < x, nb) && g - m < dmax && push!(out, (i, j, g - m))
    end
    sort(out, by = last)
end

function polish(chi2, p0, b0)
    f(q) = (c = chi2(10^q[1], 10^q[2]); isnan(c) ? 1e12 : c)
    res = optimize(f, [log10(p0), log10(b0)], NelderMead(), Optim.Options(g_tol = 1e-10, iterations = 4000))
    q = Optim.minimizer(res)
    (10^q[1], 10^q[2], Optim.minimum(res))
end

# Fine grid in (log p, log b) around (p0, b0), widened until Delta chi^2 > thr on every edge
# except where the floor mask (NaN) cuts it.
function fine_grid(chi2, p0, b0, cmin, thr; dlp = 0.05, dlb = 0.02, n_search = 61, n_final = 301, max_iter = 14)
    grid(n) = (logrange(p0 / 10^dlp, p0 * 10^dlp, n), logrange(b0 / 10^dlb, b0 * 10^dlb, n))
    for it in 1:max_iter
        pv, bv = grid(n_search)
        G = chi2_grid(chi2, pv, bv) .- cmin
        edge(v) = any(x -> !isnan(x) && x <= thr, v)
        wp = edge(G[1, :]) || edge(G[end, :])
        wb = edge(G[:, 1]) || edge(G[:, end])
        (!wp && !wb) && break
        wp && (dlp *= 1.6); wb && (dlb *= 1.6)
        it == max_iter && @warn "fine grid: contour still touches an edge after $max_iter widenings"
    end
    pv, bv = grid(n_final)
    (pv, bv, chi2_grid(chi2, pv, bv))
end

# Projection of {Delta chi^2 <= thr} onto each axis; flags if the region reaches a grid edge.
function projection(pv, bv, D, thr)
    idx = findall(x -> !isnan(x) && x <= thr, D)
    is = [I[1] for I in idx]; js = [I[2] for I in idx]
    at_edge = any(in((1, length(pv))), is) || any(in((1, length(bv))), js)
    (p = (pv[minimum(is)], pv[maximum(is)]), b = (bv[minimum(js)], bv[maximum(js)]), at_edge = at_edge)
end

# Full procedure for one model. dof = number of data minus free parameters.
function fit_model(name, chi2, p_lims, b_lims, dof; n_global = 201)
    println("── $name ──")
    t0 = time()
    pg, bg = logrange(p_lims..., n_global), logrange(b_lims..., n_global)
    Gg = chi2_grid(chi2, pg, bg)
    ig = nanargmin(Gg)
    @printf("  global grid %d x %d: min chi2 = %.3f at p = %.3e, b = %.3f  [%.0f s]\n",
            n_global, n_global, Gg[ig], pg[ig[1]], bg[ig[2]], time() - t0)
    (ig[1] in (1, n_global) || ig[2] == n_global) && @warn "$name: global minimum on the grid edge"
    lm = local_minima(Gg)
    @printf("  interior local minima with Delta chi2 < 100: %d\n", length(lm))
    for (i, j, d) in lm[1:min(end, 5)]
        @printf("    p = %.3e, b = %.3f, Delta chi2 = %.2f\n", pg[i], bg[j], d)
    end
    p, b, cmin = polish(chi2, pg[ig[1]], bg[ig[2]])
    cmin = min(cmin, Gg[ig])
    chi2r = cmin / dof
    @printf("  best fit: p = %.4e, b = %.4f, chi2 = %.3f, chi2_r = %.3f\n", p, b, cmin, chi2r)
    t1 = time()
    pf, bf, Gf = fine_grid(chi2, p, b, cmin, DCHI2_3S * max(1.0, chi2r))
    D = Gf .- cmin
    @printf("  fine grid %d x %d: min Delta chi2 = %.2e  [%.0f s]\n", length(pf), length(bf), nanmin(D), time() - t1)
    raw = projection(pf, bf, D, DCHI2_1S)
    scl = projection(pf, bf, D, DCHI2_1S * chi2r)
    (raw.at_edge || scl.at_edge) && @warn "$name: a 1-sigma region reaches the fine-grid edge"
    (name = name, p = p, b = b, chi2 = cmin, chi2r = chi2r, dof = dof, raw = raw, scaled = scl,
     global_grid = (p = pg, b = bg, G = Gg), fine_grid = (p = pf, b = bf, G = Gf), local_minima = lm)
end

# ── For the figure scripts ─────────────────────────────────────────────────────
# Saved grids of one site (written by krafla_rss_fits.jl / asal_rss_fits.jl).
load_rss_grids(site) = deserialize("reports/$(site)_rss_grids.jls")

# Fine grid cropped to the Delta chi^2 <= thr region plus a margin of `margin` times its own
# extent on each side, so the contours fill the panel. Returns (p, b, D = chi^2 - chi^2_min).
function crop_to_contour(fg, cmin; thr = DCHI2_3S, margin = 0.6)
    D = fg.G .- cmin
    m = .!isnan.(D) .& (D .<= thr)
    ii = findall(vec(any(m, dims = 2))); jj = findall(vec(any(m, dims = 1)))
    di = round(Int, margin * length(ii)); dj = round(Int, margin * length(jj))
    i1, i2 = max(1, ii[1] - di), min(length(fg.p), ii[end] + di)
    j1, j2 = max(1, jj[1] - dj), min(length(fg.b), jj[end] + dj)
    (fg.p[i1:i2], fg.b[j1:j2], D[i1:i2, j1:j2])
end
