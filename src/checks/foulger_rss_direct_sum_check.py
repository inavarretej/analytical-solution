# /// script
# dependencies = ["sympy", "mpmath"]
# ///
"""Foulger diffusion RSS from the direct sum of the published solutions.

Starts from u_F = U0 erfc(x/(2 sqrt(kappa t))) (Foulger et al. 1992, eq. 3) with b = 2 U0
and uses only linearity: no Fourier transform and no initial condition from our model.
    v_RSS = sum_{j>=0} v_F(x, tau + jT)
    u_RSS = sum_{j>=0} [u_F(x, tau + jT) - u_F(x, jT)]   (displacement since the last intrusion)
With theta = tau/T and X = x/sqrt(kappa T):
    v_RSS = b X/(4 sqrt(pi) T) sum_p (-X^2/4)^p/p! zeta(p + 3/2, theta)
    u_RSS = (b/2) erfc(X/(2 sqrt(theta)))
            - (b/sqrt(pi)) sum_p (-1)^p (X/2)^{2p+1}/(p!(2p+1)) [zeta(p + 1/2, 1 + theta) - zeta(p + 1/2)]
Run with:  uv run --script src/checks/foulger_rss_direct_sum_check.py
"""
import sympy as sp
import mpmath as mp

ok = lambda name, e: print(f"[{'PASS' if sp.simplify(e) == 0 else 'FAIL'}] {name}")
def okn(name, a, b, tol=1e-12):
    rel = abs(a - b) / max(abs(b), mp.mpf(10) ** -30)
    print(f"[{'PASS' if rel < tol else 'FAIL'}] {name} (rel. diff {float(rel):.1e})")

# ── 1. The published problem and what it shares with the step on the whole line ──
x, t, kap, U0 = sp.symbols("x t kappa U_0", positive=True)
uF = U0 * sp.erfc(x / (2 * sp.sqrt(kap * t)))
ok("U0 erfc solves u_t = kappa u_xx", sp.diff(uF, t) - kap * sp.diff(uF, x, 2))
ok("Foulger eq. 4: u_t = U0 x/(t sqrt(pi) 2 sqrt(kappa t)) e^{-x^2/4 kappa t}",
   sp.diff(uF, t) - U0 * x / (t * sp.sqrt(sp.pi) * 2 * sp.sqrt(kap * t)) * sp.exp(-x**2 / (4 * kap * t)))
print(f"[{'PASS' if sp.limit(uF, x, 0, '+') == U0 else 'FAIL'}] wall condition: u(0+, t) = U0 for every t > 0")
print(f"[{'PASS' if sp.limit(uF, t, 0, '+') == 0 else 'FAIL'}] rest condition: u(x, 0+) = 0 for x > 0")
print(f"[{'PASS' if sp.limit(uF, t, sp.oo) == U0 else 'FAIL'}] final state: u(x, oo) = U0")

# Whole-line step b H(-x) evolved with the heat kernel, compared with the flank solution
mp.mp.dps = 25
def heat_step(X, tt, bb, kk):
    g = lambda s: bb * mp.exp(-(X - s)**2 / (4 * kk * tt)) / mp.sqrt(4 * mp.pi * kk * tt)
    w = 14 * mp.sqrt(kk * tt)
    return mp.quad(g, mp.linspace(min(-w, X - w), 0, 25))
bN, kN, tN = mp.mpf(2), mp.mpf("0.7"), mp.mpf("1.3")
for X in (mp.mpf("0.5"), mp.mpf(3)):
    okn(f"x = {float(X)} > 0: heat kernel on b H(-x) = U0 erfc, b = 2 U0", heat_step(X, tN, bN, kN),
        bN / 2 * mp.erfc(X / (2 * mp.sqrt(kN * tN))))
X = mp.mpf(-2)
okn("x = -2 < 0: heat kernel on b H(-x) = b - U0 erfc(|x|...): same flank solution shifted rigidly by b",
    heat_step(X, tN, bN, kN), bN - bN / 2 * mp.erfc(-X / (2 * mp.sqrt(kN * tN))))

# EV step keeps the same wall value and the same rest state
a = sp.symbols("a", positive=True)
bS = sp.symbols("b", positive=True)
uEV = bS / sp.pi * sp.atan(a * t / x)
print(f"[{'PASS' if sp.limit(uEV, x, 0, '+') == bS / 2 else 'FAIL'}] EV step: u(0+, t) = b/2, same wall value as Foulger")
print(f"[{'PASS' if sp.limit(uEV, t, 0, '+') == 0 else 'FAIL'}] EV step: u(x, 0+) = 0 for x > 0, same rest state")
print(f"[{'PASS' if sp.limit(uEV, t, sp.oo) == bS / 2 else 'FAIL'}] EV step: u(x, oo) = b/2, same final state")

# Elastic modulus: Foulger's M is the paper's E/(1 - nu^2)
lam, mu = sp.symbols("lambda mu", positive=True)
E, nu = mu * (3 * lam + 2 * mu) / (lam + mu), lam / (2 * (lam + mu))
ok("M = 4 mu (lam + mu)/(lam + 2 mu) = E/(1 - nu^2)", 4 * mu * (lam + mu) / (lam + 2 * mu) - E / (1 - nu**2))

# ── 2. Direct sum: velocity ──────────────────────────────────────────────────
b_ = mp.mpf("2.81")
T_ = b_ / mp.mpf("0.018")                               # yr, T = b/V
k_ = mp.mpf("2.70") * mp.mpf(365 * 24 * 3600) / 1e6     # km^2/yr
b_km = b_ / 1000
L = mp.sqrt(k_ * T_)

def vF(xx, tt):
    return b_km * xx / (4 * mp.sqrt(mp.pi * k_)) * tt**-1.5 * mp.exp(-xx**2 / (4 * k_ * tt))
def uF_num(xx, tt):
    return b_km / 2 * mp.erfc(xx / (2 * mp.sqrt(k_ * tt))) if tt > 0 else mp.mpf(0)

# Reference: explicit terms plus an Euler-Maclaurin tail built from u_F and v_F alone. mp.nsum is
# not used here: its Richardson extrapolation assumes integer powers and the tail goes as j^{-3/2}.
N_REF = 400
def tail(f, F_int, j0):
    d = lambda n: mp.diff(f, j0, n)
    return F_int(j0) + f(j0) / 2 - d(1) / 12 + d(3) / 720 - d(5) / 30240 + d(7) / 1209600
def v_brute(xx, ta):
    f = lambda j: vF(xx, ta + j * T_)
    # int_{j0}^inf v_F(tau + jT) dj = (u_F(oo) - u_F(tau + j0 T))/T
    F_int = lambda j0: (b_km / 2 - uF_num(xx, ta + j0 * T_)) / T_
    return mp.fsum(f(j) for j in range(N_REF)) + tail(f, F_int, N_REF)
def u_brute(xx, ta):
    # u_F(tau + jT) - u_F(jT) = int_0^tau v_F(s + jT) ds, so the same reference applies
    return mp.quad(lambda s: v_brute(xx, s), [0, ta / 8, ta / 2, ta]) if ta > 0 else mp.mpf(0)

def v_hurwitz(xx, ta):
    X, th = xx / L, ta / T_
    return b_km * X / (4 * mp.sqrt(mp.pi) * T_) * mp.nsum(lambda p: (-X**2 / 4)**p / mp.factorial(p) * mp.zeta(p + 1.5, th), [0, mp.inf])
def u_hurwitz(xx, ta):
    X, th = xx / L, ta / T_
    S = mp.nsum(lambda p: (-1)**p * (X / 2)**(2 * p + 1) / (mp.factorial(p) * (2 * p + 1))
                * (mp.zeta(p + 0.5, 1 + th) - mp.zeta(p + 0.5)), [0, mp.inf])
    return b_km / 2 * mp.erfc(X / (2 * mp.sqrt(th))) - b_km / mp.sqrt(mp.pi) * S

for xx, ta in ((5, 12), (40, 17), (80, 60)):
    xx, ta = mp.mpf(xx), mp.mpf(ta)
    okn(f"v_RSS: Hurwitz series = direct sum, x={float(xx)} km, tau={float(ta)} yr [{float(v_brute(xx, ta) * 1e6):.4f} mm/yr]",
        v_hurwitz(xx, ta), v_brute(xx, ta), tol=1e-9)
    okn(f"u_RSS: Hurwitz series = direct sum, x={float(xx)} km, tau={float(ta)} yr [{float(u_brute(xx, ta) * 1e6):.3f} mm]",
        u_hurwitz(xx, ta), u_brute(xx, ta), tol=1e-9)

# ── 3. Same quantity as the integral form and as the code's differences ──────
def Theta(th, X):
    ymax = mp.sqrt(60 / th)
    nodes = sorted(set([0] + [min(ymax, n * mp.pi / X) for n in range(1, int(ymax * X / mp.pi) + 2)]))
    return mp.quad(lambda y: y * mp.sin(X * y) * mp.exp(-th * y**2) / (-mp.expm1(-y**2)) if y > 0 else X, nodes)
xx, ta = mp.mpf(40), mp.mpf(17)
okn("direct sum = (b/(pi T)) Theta(theta, X), integral from the earlier note", v_brute(xx, ta), b_km / (mp.pi * T_) * Theta(ta / T_, xx / L), tol=1e-9)
for Xkm, ref in ((5, 21.060), (10, 41.508), (40, 124.398)):
    du = (u_hurwitz(mp.mpf(Xkm), mp.mpf(17)) - u_hurwitz(mp.mpf(Xkm), mp.mpf(12))) * 1e6
    print(f"[{'PASS' if abs(du - ref) < 1e-3 else 'FAIL'}] u_RSS(17 yr) - u_RSS(12 yr), x={Xkm} km: {float(du):.3f} mm (code/earlier checks: {ref})")

# ── 4. Conservation in physical space: the sum telescopes ────────────────────
for xx in (5, 40, 200):
    xx = mp.mpf(xx)
    partial = mp.fsum(uF_num(xx, (j + 1) * T_) - uF_num(xx, j * T_) for j in range(4000))
    print(f"[{'PASS' if abs(partial - uF_num(xx, 4000 * T_)) < mp.mpf(10)**-20 else 'FAIL'}] partial sum to j=N telescopes to u_F(x, (N+1)T), x={float(xx)} km")
    okn(f"u_RSS(T-) = b/2 from the series, x={float(xx)} km", u_hurwitz(xx, T_ * (1 - mp.mpf(10)**-14)), b_km / 2, tol=1e-9)
X_ = sp.symbols("X", positive=True)
print(f"[{'PASS' if sp.simplify((sp.erfc(X_ / 2) + sp.erf(X_ / 2) - 1).rewrite(sp.erf)) == 0 else 'FAIL'}] theta = 1: erfc(X/2) + erf(X/2) = 1, since zeta(s, 2) - zeta(s) = -1 for every s")
okn("zeta(1/2, 2) - zeta(1/2) = -1 (continued value used by the p = 0 term)", mp.zeta(0.5, 2) - mp.zeta(0.5), mp.mpf(-1))

# ── 5. Axis behaviour and far field ──────────────────────────────────────────
xx, ta = mp.mpf("0.05"), mp.mpf(40)
okn("near axis: v_RSS -> x b zeta(3/2, theta)/(4 sqrt(pi kappa T^3))", v_brute(xx, ta),
    xx * b_km * mp.zeta(1.5, ta / T_) / (4 * mp.sqrt(mp.pi * k_ * T_**3)), tol=1e-4)
okn("u_RSS at the wall: u(0+, T-) = b/2, the wall moves only during intrusions", u_hurwitz(mp.mpf("1e-6"), T_ * (1 - mp.mpf(10)**-14)), b_km / 2, tol=1e-6)
Xf = mp.mpf(400)
v_mean = mp.quad(lambda s: v_brute(Xf, s), [0, T_ / 4, T_ / 2, T_]) / T_
okn("cycle mean of v_RSS = b/(2T) = V/2 at x = 400 km", v_mean, b_km / (2 * T_), tol=1e-6)
