using CSV, DataFrames, Printf, Optim, Dates

include("../figures/asal_v_constrained_common.jl")   # data, V, T floor, weighted_chi2, mu_L, nu_L, H, E_L

# Asal EVE: profile chi2 along the Maxwell length ell_M = a tau_R, without the shared-modulus closure.
# The forward model depends on (a, b, V, tau_R) only, and tau_R = eta/mu_m with eta from a gives
#   ell_M = a tau_R = (mu_L/mu_m) H/(1 - nu),   r := mu_m/mu_L,
# so a fixed r fixes ell_M independently of (a, b). For each r, chi2 is minimised over (a, b) with
# T = b/V, V = 13 mm/yr, b >= V T_min (same data, conventions and split forms as asal_rss_fits.jl).
# r = 1 is the paper's EVE fit; ell_M -> 0 is the EV limit. Continuation from r = 1 in both directions.
# Run with:  julia -t auto --project=. src/checks/asal_eve_ellM_profile.jl

logmsg(s) = (println("[$(Dates.format(now(), "HH:MM:SS"))] ", s); flush(stdout))
V     = V_cases[1].V
b_min = V * T_min_no_repeat
ell1  = H / (1 - nu_L)                 # ell_M under the shared-modulus closure (r = 1)
chi2_EV, chi2r_EV = 364.766, 7.930     # reports/asal_rss_fits_report.txt (2026-11-10)

# One threaded pass over the 33 + 1 time-series epochs and the 15 profile points
const ts_t = vcat(obs_t, t_ref_s)
function chi2_ell(a, b, ell)
    (a <= 0 || b < b_min || b > 20.0) && return 1e12
    tR = ell / a
    T  = b / V
    u  = zeros(length(ts_t)); v = zeros(N_prof)
    Threads.@threads :dynamic for i in 1:(length(ts_t) + N_prof)
        if i <= length(ts_t)
            u[i] = 2 * get_u_css_maxwell_split(x0_m, mod(ts_t[i], T), b, V, a, tR) * 1000
        else
            j = i - length(ts_t)
            v[j] = get_v_css_maxwell_split(x_rel(prof_x_m[j]), mod(t_epoch_profile, T), b, V, a, tR) * 1000 * yr +
                   V * yr * 1000 / 2
        end
    end
    weighted_chi2(u[1:end-1] .- u[end], obs_dL, obs_sig) + weighted_chi2(v, prof_v, prof_sig)
end

function fit_ell(ell, a0, b0)
    g(q) = chi2_ell(10^q[1], 10^q[2], ell)
    r = optimize(g, [log10(a0), log10(b0)], NelderMead(), Optim.Options(x_abstol = 1e-5, f_reltol = 1e-9, iterations = 400))
    q = Optim.minimizer(r)
    (a = 10^q[1], b = 10^q[2], chi2 = Optim.minimum(r), conv = Optim.converged(r))
end

if get(ENV, "PROBE", "0") == "1"
    for r in (1.0, 10.0, 100.0)
        t = @elapsed c = chi2_ell(6.9524e-5, 0.6424, ell1 / r)
        logmsg(@sprintf("probe r = %6.1f  chi2 = %.3f  [%.2f s]", r, c, t))
    end
    exit()
end

# r grid: log-spaced 0.2 .. 100 plus seismic-like values (mu_m = 40, 48, 56, 64, 70 GPa)
r_special = [40e9, 48e9, 56e9, 64e9, 70e9] ./ mu_L
r_down = sort(unique(vcat(10 .^ range(0, 2, length = 13), r_special)))            # 1 .. 100 (ell_M decreasing)
r_up   = reverse(10 .^ range(log10(0.2), 0, length = 6))[2:end]                   # < 1 (ell_M increasing)

rows = NamedTuple[]
for branch in (r_down, r_up)
    a0, b0 = 6.9524e-5, 0.6424                                                     # paper EVE fit (r = 1)
    for r in branch
        ell = ell1 / r
        t = @elapsed f = fit_ell(ell, a0, b0)
        a0, b0 = f.a, f.b
        tR  = ell / f.a
        eta = E_L * H / (2 * f.a * (1 - nu_L^2))
        row = (r = r, mu_m_GPa = r * mu_L / 1e9, ell_M_km = ell / 1e3, a = f.a, b = f.b, T_yr = f.b / V / yr,
               tau_R_yr = tR / yr, eta = eta, chi2 = f.chi2, dchi2_EV = f.chi2 - chi2_EV,
               dchi2_scaled = (f.chi2 - chi2_EV) / chi2r_EV, converged = f.conv)
        push!(rows, row)
        logmsg(@sprintf("r = %7.3f  mu_m = %6.1f GPa  ell_M = %8.3f km  a = %.3e  b = %.4f  T = %5.1f yr  tau_R = %7.3f yr  chi2 = %.3f  dchi2 = %7.2f  [%.0f s]",
                        r, row.mu_m_GPa, row.ell_M_km, f.a, f.b, row.T_yr, row.tau_R_yr, f.chi2, row.dchi2_EV, t))
        CSV.write("reports/asal_eve_ellM_profile.csv", sort(DataFrame(rows), :ell_M_km))
    end
end
logmsg("done; reports/asal_eve_ellM_profile.csv")
