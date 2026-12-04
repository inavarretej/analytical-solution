# Check of the past-dike background (Heki sum without n = 0) used by the
# hybrid STEP + RSS model, against a direct sum of STEP responses.
#
#   sum_{n>=1} v_STEP(x, tau + nT)            vs  get_v_css_past
#   sum_{n>=1} [u_STEP(tau_f+nT) - u_STEP(tau_i+nT)]  vs  diff_css_past
#
# Both direct sums converge like 1/n^2; they are summed to n = N and the tail
# n > N is added from the large-n form of each term,
#   v_STEP ~ (b x / (pi a)) / (tau + nT)^2,
#   du     ~ (b x / (pi a)) [1/(tau_i + nT) - 1/(tau_f + nT)],
# with sum_{n>N} 1/(c + nT)^2 ~ 1 / (T^2 (N + c/T + 1/2)).
# Also checks the shift identity (= RSS at tau + T) and the far-field V/2.
#
# Run: julia --project=. src/checks/hybrid_rss_past_check.jl
using Printf
include("../models/viscous.jl")

const N = 2_000_000
b, a, v = 1.7, 2.0e-6, 0.018 / (3600 * 24 * 365)   # m, m/s, m/s
T = b / v
yr = 3600 * 24 * 365.0

function v_direct(x, tau)
    s = sum(get_v_step(x, tau + n * T, b, a) for n in 1:N)
    c = tau
    s + (b * x / (pi * a)) / (T^2 * (N + c / T + 0.5))
end

function du_direct(x, ti, tf)
    s = sum(get_u_step(x, tf + n * T, b, a) - get_u_step(x, ti + n * T, b, a) for n in 1:N)
    # tail: sum_{n>N} [1/(ti+nT) - 1/(tf+nT)] = (tf-ti) sum 1/((ti+nT)(tf+nT)) ~ (tf-ti)/(T^2 (N + (ti+tf)/(2T) + 1/2))
    s + (b * x / (pi * a)) * (tf - ti) / (T^2 * (N + (ti + tf) / (2T) + 0.5))
end

n_fail = 0
function check(name, got, ref; rtol = 1e-8)
    ok = abs(got - ref) <= rtol * max(abs(ref), 1e-30)
    global n_fail += !ok
    @printf("%-5s %-46s got % .12e  ref % .12e  rel %.1e\n", ok ? "PASS" : "FAIL", name, got, ref, abs(got - ref) / max(abs(ref), 1e-30))
end

println("T = $(round(T / yr, digits = 1)) yr, aT = $(round(a * T / 1e3, digits = 1)) km")
for (xkm, tyr) in ((5.0, 12.0), (-20.0, 15.0), (60.0, 2.0), (-150.0, 17.0))
    x, tau = xkm * 1e3, tyr * yr
    check("v_past x=$(xkm) km tau=$(tyr) yr", get_v_css_past(x, tau, b, v, a), v_direct(x, tau))
    check("v_past = v_RSS(tau+T)", get_v_css_past(x, tau, b, v, a), get_v_css(x, tau + T, b, v, a); rtol = 1e-10)
end
for (xkm, ti, tf) in ((5.0, 12.0, 15.0), (-20.0, 12.0, 17.0), (135.0, 12.0, 17.0))
    x = xkm * 1e3
    check("du_past x=$(xkm) km $(ti)-$(tf) yr", diff_css_past(x, ti * yr, tf * yr, b, v, a)[1], du_direct(x, ti * yr, tf * yr))
end
check("far field v_past(x = 1e4 aT) = V/2", get_v_css_past(1e4 * a * T, 10yr, b, v, a), v / 2; rtol = 1e-4)

println(n_fail == 0 ? "\nALL PASS" : "\n$n_fail FAILED")
exit(n_fail == 0 ? 0 : 1)
