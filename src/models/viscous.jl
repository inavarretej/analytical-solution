# Viscous forward models: absolute displacements, velocities, and
# differenced displacements between two observation epochs.
#
using SpecialFunctions

# ── Absolute displacement profiles ────────────────────────────────────────────

# RSS (Recurrent Steady State): infinite periodic sum of STEP responses,
# elapsed times tau, tau+T, tau+2T, ... since each past intrusion. Reducing
# that sum via the Digamma/Gamma functions gives prefactor b/pi (NOT 2b/pi --
# an earlier derivation mis-indexed the sum and doubled the amplitude; see
# vault note "Factor-of-2 error in the EV RSS velocity formula" / "From STEP
# to RSS velocity (corrected derivation)"). With this prefactor,
# int_0^T v_RSS dtau = b/2 per flank, matching the STEP far-field plateau
# u^STEP(x,inf)=b/2 exactly -- the RSS never contradicts the single-event
# limit, it reproduces it once per cycle.
#
# T = b/v is kept as the defining relation (unchanged): callers that already
# construct v = b/T_target to select a target recurrence interval continue to
# get exactly T_target here, unaffected by this fix. What changes is that the
# model's own far-field asymptotic velocity is now v/2, not v -- so a caller
# that wants the true physical plate rate V to be reproduced at x->infinity
# must pass v = 2V, not v = V.
function get_u_css(x, tau, b, v, a)
    T  = b / v
    z  = (tau / T) + im * (abs(x) / (a * T))
    z0 = im * (abs(x) / (a * T))
    return sign(x) * (b / pi) * imag(loggamma(z) - loggamma(z0))
end

function get_u_step(x, tau, b, a)
    return (b / pi) * atan.(a * tau ./ x)
end

# Foulger et al. (1992) diffusion model, written in terms of the full dike
# opening b (their dike of width 2 U0, so U0 = b/2): u = (b/2) erfc(...).
function get_u_foulger(x, tau, kappa, b)
    z = x / (2 * sqrt(kappa * tau))
    return (b / 2) * erfc(z)
end

# ── Velocity profiles ──────────────────────────────────────────────────────────

function get_v_css(x, tau, b, v_plate, a)
    T = b / v_plate
    z = (tau / T) + im * (abs(x) / (a * T))
    return sign(x) * (b / (pi * T)) * imag(digamma(z))
end

function get_v_step(x, tau, b, a)
    return (b * a / pi) * (x / (x^2 + (a * tau)^2))
end

function get_v_foulger(x, tau, kappa, b)
    (kappa <= 0 || tau <= 0) && return 0.0
    exp1 = -x^2 / (4 * kappa * tau)
    return (b / (2 * tau * sqrt(pi))) * (x / (2 * sqrt(kappa * tau))) * exp(exp1)
end

# ── Differenced displacements (prediction between two epochs) ─────────────────

diff_step(x, tau_i, tau_f, b, a) =
    get_u_step.(x, tau_f, b, a) .- get_u_step.(x, tau_i, b, a)

diff_foulger(x, tau_i, tau_f, b, kappa) =
    get_u_foulger.(x, tau_f, kappa, b) .- get_u_foulger.(x, tau_i, kappa, b)

# ── Foulger diffusion model in RSS ────────────────────────────────────────────
# Sum of the single-dike response over past intrusions at tau + nT, T = b/v
# (vault note "Foulger diffusion model in recurrent steady state (RSS) - full
# derivation", Route 3; checks in src/checks/foulger_rss_check.py). The first
# N terms are summed explicitly. The tail n >= N is summed in closed form with
# Hurwitz zeta functions after expanding exp(-c/t) (velocity) or erfc
# (displacement) in powers of c/t, c = x^2/(4 kappa); N is chosen so that
# c/(NT) <= 0.05 and the expansion converges in a few terms.
foulger_rss_N(c, T) = max(200, ceil(Int, 20 * c / T))

function get_v_foulger_rss(x, tau, kappa, b, v)
    x == 0 && return 0.0
    T, X = b / v, abs(x)
    c    = X^2 / (4 * kappa)
    N    = foulger_rss_N(c, T)
    head = sum(get_v_foulger(X, tau + n * T, kappa, b) for n in 0:N-1)
    tail, coef = 0.0, T^-1.5          # coef = (-c/T)^j / j! * T^-1.5
    for j in 0:60
        term = coef * zeta(1.5 + j, N + tau / T)
        tail += term
        abs(term) < 1e-17 * abs(tail) && break
        coef *= -c / (T * (j + 1))
    end
    return sign(x) * (head + b * X / (4 * sqrt(pi * kappa)) * tail)
end

# Displacement between tau_i and tau_f of the same cycle. Tail from
# erfc(y) = 1 - (2/sqrt(pi)) sum_j (-1)^j y^(2j+1) / (j! (2j+1)), y^2 = c/t.
function diff_foulger_rss_scalar(x, tau_i, tau_f, b, kappa, v)
    x == 0 && return 0.0
    T, X = b / v, abs(x)
    c    = X^2 / (4 * kappa)
    N    = foulger_rss_N(c, T)
    head = sum(get_u_foulger(X, tau_f + n * T, kappa, b) - get_u_foulger(X, tau_i + n * T, kappa, b) for n in 0:N-1)
    tail, coef = 0.0, sqrt(c / T)     # coef = (-c/T)^j / j! * sqrt(c/T)
    for j in 0:60
        term = coef / (2j + 1) * (zeta(j + 0.5, N + tau_f / T) - zeta(j + 0.5, N + tau_i / T))
        tail += term
        abs(term) < 1e-17 * abs(tail) && break
        coef *= -c / (T * (j + 1))
    end
    return sign(x) * (head - (b / sqrt(pi)) * tail)
end

diff_foulger_rss(x, tau_i, tau_f, b, kappa, v) =
    diff_foulger_rss_scalar.(x, tau_i, tau_f, b, kappa, v)

diff_css(x, tau_i, tau_f, b, v_plate, a) =
    get_u_css.(x, tau_f, b, v_plate, a) .-
    get_u_css.(x, tau_i, b, v_plate, a)

# ── Past-dike background: Heki sum without the n = 0 term ─────────────────────
# sum_{n>=1} STEP(tau + nT), T = b/v: the dikes before the most recent one,
# the latter replaced by a separate STEP of its own opening (hybrid model).
# By psi(z+1) = psi(z) + 1/z (and lnGamma(z+1) = lnGamma(z) + ln z) the
# removed n = 0 term is exactly the STEP, so the sum is RSS - STEP(b), which
# also equals the RSS evaluated at tau + T. Far-field velocity is still v/2.
# Checks: src/checks/hybrid_rss_past_check.jl. Only velocities and epoch
# differences are defined (the displacement sum itself diverges).
get_v_css_past(x, tau, b, v, a) = x == 0 ? 0.0 : get_v_css(x, tau, b, v, a) - get_v_step(x, tau, b, a)

diff_css_past(x, tau_i, tau_f, b, v, a) =
    diff_css(x, tau_i, tau_f, b, v, a) .- diff_step(x, tau_i, tau_f, b, a)

# Hybrid model: last event of opening b1 (STEP) on top of a background of
# earlier dikes of opening b2 every T = b2/v (phase: the last background dike
# came T before the event). One shared a.
get_v_hybrid(x, tau, b1, b2, v, a) = get_v_step(x, tau, b1, a) + get_v_css_past(x, tau, b2, v, a)

diff_hybrid(x, tau_i, tau_f, b1, b2, v, a) =
    diff_step(x, tau_i, tau_f, b1, a) .+ diff_css_past(x, tau_i, tau_f, b2, v, a)
