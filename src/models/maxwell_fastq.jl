# Fast EVE RSS displacement differences at fixed stations, for the wide chi^2 grids.
#
# Same quantity as get_u_css_maxwell_split(x, tau_f, ...) - get_u_css_maxwell_split(x, tau_i, ...)
# (maxwell.jl), evaluated with a precomputed quadrature. With the shared-modulus closure
# tau_R = H/(a(1 - nu)), the Maxwell length ell = a tau_R = H/(1 - nu) does not depend on
# (a, b). In q = ell k the decay rate is alpha = q / (tau_R (1 + q)) and the station enters
# only through X = x/ell, so the kernel sin(qX)/q times the quadrature weights is a fixed
# matrix. Each evaluation is then one matrix-vector product.
#
#   du(x) = sgn(x) (b/2) dF_inf + (b/pi) int_0^Q sin(qX)/q [dF(q) - dF_inf] dq,
#   dF(q) = (e^{-alpha tau_i} - e^{-alpha tau_f}) / (1 - e^{-alpha T}),  T = b/V,
#   dF_inf = same with alpha -> 1/tau_R.
# The bracket is O(1/q), so the integrand decays as sin(qX)/q^2 and the cut at Q leaves an
# error of order 1/(X Q^2). Panels of width dq <= pi/(2 max|X|) with Gauss-Legendre nodes.
# Checked against the adaptive split form in src/checks/eve_fastq_check.jl.
using QuadGK: gauss

struct EVEFastQ
    ell::Float64
    sgnx::Vector{Float64}
    q::Vector{Float64}
    K::Matrix{Float64}      # K[i, j] = w_j sin(q_j X_i) / q_j
end

function EVEFastQ(x::AbstractVector, ell; Q = nothing, n_gl = 16)
    X  = abs.(x) ./ ell
    Qc = Q === nothing ? max(2.0e3, 50.0 / minimum(X[X .> 0])) : Q
    dq = min(0.5, pi / (2 * maximum(X)))
    n_panel = ceil(Int, Qc / dq)
    t, w = gauss(n_gl)
    edges = range(0.0, Qc, length = n_panel + 1)
    q  = Vector{Float64}(undef, n_panel * n_gl)
    wq = similar(q)
    for p in 1:n_panel
        lo, hi = edges[p], edges[p + 1]
        h = (hi - lo) / 2
        for i in 1:n_gl
            q[(p - 1) * n_gl + i]  = lo + h * (t[i] + 1)
            wq[(p - 1) * n_gl + i] = h * w[i]
        end
    end
    K = [wq[j] * sin(q[j] * X[i]) / q[j] for i in eachindex(X), j in eachindex(q)]
    EVEFastQ(ell, sign.(x), q, K)
end

# Displacement between phases tau_i < tau_f of the same cycle, at the stations of F.
function eve_rss_du(F::EVEFastQ, tau_i, tau_f, a, b, V)
    tau_R = F.ell / a
    T     = b / V
    dFinf = (exp(-tau_i / tau_R) - exp(-tau_f / tau_R)) / -expm1(-T / tau_R)
    g = similar(F.q)
    @inbounds for j in eachindex(F.q)
        al   = F.q[j] / (tau_R * (1 + F.q[j]))
        g[j] = (exp(-al * tau_i) - exp(-al * tau_f)) / -expm1(-al * T) - dFinf
    end
    return F.sgnx .* ((b / 2) .* dFinf .+ (b / pi) .* (F.K * g))   # K uses |x|: odd in x
end
