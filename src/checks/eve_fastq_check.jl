# Check of the fast EVE RSS displacement differences (src/models/maxwell_fastq.jl) against the
# adaptive split form used so far (get_u_css_maxwell_split, maxwell.jl), at the 37 Krafla
# stations, over the range of the wide chi^2 grids.
# Run with:  julia --project=. src/checks/eve_fastq_check.jl
using CSV, DataFrames, Printf, Random, Statistics
include("../models/maxwell.jl")
include("../models/maxwell_fastq.jl")
include("../parameters.jl")   # H, nu_L

yr = 3600.0 * 24 * 365
V  = 0.018 / yr
F  = CSV.read("data/extracted_data.csv", DataFrame)
Hh = CSV.read("data/hofton.csv", DataFrame)
xf, sf = F.X .* 1e3, F.SD ./ 100
xh, sh = Hh.X .* 1e3, Hh.SD ./ 100
tf = ((1987 - 1975) * yr, (1990 - 1975) * yr)
th = ((1987 - 1975) * yr, (1992 - 1975) * yr)
ell = H / (1 - nu_L)

ref(x, ti, tf_, a, b) = get_u_css_maxwell_split.(x, tf_, b, V, a, ell / a) .-
                        get_u_css_maxwell_split.(x, ti, b, V, a, ell / a)

t_build = @elapsed (Qf = EVEFastQ(xf, ell); Qh = EVEFastQ(xh, ell))
Qf2, Qh2 = EVEFastQ(xf, ell; Q = 2e4, n_gl = 24), EVEFastQ(xh, ell; Q = 2e4, n_gl = 24)
@printf("ell = %.3f km, nodes: Foulger %d, Hofton %d (built in %.1f s)\n", ell / 1e3, length(Qf.q), length(Qh.q), t_build)

rng = MersenneTwister(1)
b_min = V * th[2]                     # T >= 17 yr: no new episode within the record
n = 60
worst_ref, worst_self, worst_sig = 0.0, 0.0, 0.0
t_fast, t_ref = 0.0, 0.0
for i in 1:n
    a = 10^(-6.5 + 3.5 * rand(rng))  # 3e-7 .. 1e-3 m/s
    b = exp(log(b_min) + (log(10.0) - log(b_min)) * rand(rng))
    global t_fast += @elapsed (df = eve_rss_du(Qf, tf..., a, b, V); dh = eve_rss_du(Qh, th..., a, b, V))
    global t_ref  += @elapsed (rf = ref(xf, tf..., a, b); rh = ref(xh, th..., a, b))
    df2, dh2 = eve_rss_du(Qf2, tf..., a, b, V), eve_rss_du(Qh2, th..., a, b, V)
    e_ref  = max(maximum(abs.(df .- rf)), maximum(abs.(dh .- rh)))
    e_self = max(maximum(abs.(df .- df2)), maximum(abs.(dh .- dh2)))
    e_sig  = max(maximum(abs.(df .- rf) ./ sf), maximum(abs.(dh .- rh) ./ sh))
    global worst_ref, worst_self, worst_sig = max(worst_ref, e_ref), max(worst_self, e_self), max(worst_sig, e_sig)
    e_sig > 1e-3 && @printf("  a = %.2e, b = %.3f: max |fast - ref| = %.2e m = %.2e sigma\n", a, b, e_ref, e_sig)
end
@printf("max |fast - adaptive|      = %.2e m  (%.2e of the smallest data sigma)\n", worst_ref, worst_sig)
@printf("max |fast - fast(Q=2e4)|   = %.2e m\n", worst_self)
@printf("time per (a, b), 37 stations: fast %.4f s, adaptive %.4f s (x%.0f)\n", t_fast / n, t_ref / n, t_ref / t_fast)
println(worst_sig < 1e-3 ? "PASS: differences below 1e-3 sigma" : "FAIL: differences reach 1e-3 sigma")
