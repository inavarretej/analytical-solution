# /// script
# dependencies = ["sympy", "mpmath"]
# ///
"""Checks of the single-derivation form of the Foulger diffusion RSS.

Finite sum over past intrusions -> N to infinity -> geometric sum inside the
Fourier integral (same steps as the EV and EVE RSS). With theta = tau/T and
X = x/sqrt(kappa T):
    v_RSS = (b/(pi T)) Theta(theta, X),
    Theta = int_0^inf y sin(X y) e^{-theta y^2} / (1 - e^{-y^2}) dy
    u_RSS = (b/pi) int_0^inf sin(X y)/y (1 - e^{-theta y^2}) / (1 - e^{-y^2}) dy
Run with:  uv run --script src/checks/foulger_rss_single_expression_check.py
"""
import sympy as sp
import mpmath as mp

ok = lambda name, e: print(f"[{'PASS' if sp.simplify(e) == 0 else 'FAIL'}] {name}")
def okn(name, a, b, tol=1e-12):
    rel = abs(a - b) / max(abs(b), mp.mpf(10) ** -30)
    print(f"[{'PASS' if rel < tol else 'FAIL'}] {name} (rel. diff {float(rel):.1e})")

# ── 1. Fourier form of the STEP response ─────────────────────────────────────
x, k, t, kap, b, al = sp.symbols("x k t kappa b alpha", positive=True)
I_vel = sp.integrate(k * sp.sin(k * x) * sp.exp(-al * k**2), (k, 0, sp.oo))
ok("int_0^inf k sin(kx) e^{-al k^2} dk = x sqrt(pi)/(4 al^{3/2}) e^{-x^2/(4 al)}",
   I_vel - x * sp.sqrt(sp.pi) / (4 * al**sp.Rational(3, 2)) * sp.exp(-x**2 / (4 * al)))
ok("v_STEP = (b kappa/pi) int k sin(kx) e^{-kappa k^2 t} dk = code get_v_foulger",
   b * kap / sp.pi * I_vel.subs(al, kap * t)
   - b * x / (4 * sp.sqrt(sp.pi * kap)) * t**sp.Rational(-3, 2) * sp.exp(-x**2 / (4 * kap * t)))
ok("d/dt of (1 - e^{-kappa k^2 t}) sin(kx)/k = kappa k sin(kx) e^{-kappa k^2 t}",
   sp.diff((1 - sp.exp(-kap * k**2 * t)) * sp.sin(k * x) / k, t) - kap * k * sp.sin(k * x) * sp.exp(-kap * k**2 * t))

mp.mp.dps = 25
def u_step_fourier(X, bb, kk, tt):
    # Dirichlet part exact, Gaussian part numerically
    g = lambda q: mp.sin(q * X) / q * mp.exp(-kk * q**2 * tt)
    return bb / mp.pi * (mp.pi / 2 - mp.quad(g, mp.linspace(0, 12 / mp.sqrt(kk * tt), 25)))
okn("u_STEP Fourier form = (b/2) erfc(x/(2 sqrt(kappa t)))",
    u_step_fourier(mp.mpf(3), mp.mpf(2), mp.mpf("0.7"), mp.mpf("1.3")),
    mp.mpf(2) / 2 * mp.erfc(3 / (2 * mp.sqrt(mp.mpf("0.7") * mp.mpf("1.3")))))

# ── 2. Geometric sum ─────────────────────────────────────────────────────────
lam, tau, T = sp.symbols("lambda tau T", positive=True)
r = sp.exp(-lam * T)
j_, rr = sp.symbols("j", integer=True, nonnegative=True), sp.symbols("r", positive=True)
geo = sp.summation(rr**j_, (j_, 0, sp.oo)).args[0][0].subs(rr, r)
ok("sum_j lam e^{-lam(tau + jT)} = lam e^{-lam tau}/(1 - e^{-lam T})", lam * sp.exp(-lam * tau) * geo - lam * sp.exp(-lam * tau) / (1 - r))
ok("sum_j (e^{-lam jT} - e^{-lam(tau + jT)}) = (1 - e^{-lam tau})/(1 - e^{-lam T})", (1 - sp.exp(-lam * tau)) * geo - (1 - sp.exp(-lam * tau)) / (1 - r))
ok("kernel -> 1/T as lam -> 0", sp.limit(lam * sp.exp(-lam * tau) / (1 - sp.exp(-lam * T)), lam, 0) - 1 / T)
# Denominator D = 1 - e^{-lam T} kept as a constant symbol: otherwise sympy opens a Piecewise
# branch for e^{lam T} = 1, which cannot occur for lam T > 0.
D_ = sp.symbols("D", positive=True)
ok("int_0^T lam e^{-lam s}/(1 - e^{-lam T}) ds = 1 (conservation, every k)",
   (sp.integrate(lam * sp.exp(-lam * tau) / D_, (tau, 0, T)) - 1).subs(D_, 1 - r))
s_ = sp.Symbol("s", positive=True)
ok("int_0^tau kernel ds = (1 - e^{-lam tau})/(1 - e^{-lam T}) (u_RSS from v_RSS)",
   (sp.integrate(lam * sp.exp(-lam * s_) / D_, (s_, 0, tau)) - (1 - sp.exp(-lam * tau)) / D_).subs(D_, 1 - r))

# ── 3. Single expression vs the sum over past intrusions ─────────────────────
yr = mp.mpf(365 * 24 * 3600)
kN, bN, V = mp.mpf("2.70"), mp.mpf("2.81"), mp.mpf("0.018") / yr
TN = bN / V
L = mp.sqrt(kN * TN)

def Theta(th, X):
    ymax = mp.sqrt(60 / th)
    nodes = [0] + [min(ymax, n * mp.pi / X) for n in range(1, int(ymax * X / mp.pi) + 2)]
    nodes = sorted(set(nodes))
    f = lambda y: y * mp.sin(X * y) * mp.exp(-th * y**2) / (-mp.expm1(-y**2)) if y > 0 else X
    return mp.quad(f, nodes)

def v_sum(X_m, ta, N0=200):
    c = X_m**2 / (4 * kN)
    vF = lambda tt: bN * X_m / (4 * mp.sqrt(mp.pi * kN)) * tt**-1.5 * mp.exp(-c / tt)
    tail = mp.nsum(lambda j: (-c)**j / mp.factorial(j) * TN**(-(1.5 + j)) * mp.zeta(1.5 + j, N0 + ta / TN), [0, mp.inf])
    return mp.fsum(vF(ta + n * TN) for n in range(N0)) + bN * X_m / (4 * mp.sqrt(mp.pi * kN)) * tail

for Xkm, th in ((5, 0.05), (40, 0.3), (120, 0.8)):
    Xm = mp.mpf(Xkm) * 1000
    a1 = bN / (mp.pi * TN) * Theta(mp.mpf(th), Xm / L)
    okn(f"v_RSS single expression = sum over intrusions, x={Xkm} km, tau={th}T [{float(a1 * yr * 1e3):.4f} mm/yr]",
        a1, v_sum(Xm, mp.mpf(th) * TN))

def u_rss(X, th):
    ymax = mp.sqrt(60 / min(th, 1))
    f = lambda y: mp.sin(X * y) / y * (-mp.expm1(-th * y**2)) / (-mp.expm1(-y**2)) if y > 0 else X * th
    # beyond ymax the fraction is 1 to e^{-60}: Dirichlet tail in closed form via Si
    nodes = sorted(set([0] + [min(ymax, n * mp.pi / X) for n in range(1, int(ymax * X / mp.pi) + 2)]))
    return mp.quad(f, nodes) + (mp.pi / 2 - mp.si(X * ymax))

for Xkm, ref in ((5, 21.060), (10, 41.508), (40, 124.398)):
    X = mp.mpf(Xkm) * 1000 / L
    du = bN / mp.pi * (u_rss(X, 17 * yr / TN) - u_rss(X, 12 * yr / TN))
    print(f"[{'PASS' if abs(du * 1e3 - ref) < 1e-3 else 'FAIL'}] u_RSS(17 yr) - u_RSS(12 yr), x={Xkm} km: {float(du * 1e3):.3f} mm (sum over intrusions: {ref})")

okn("u_RSS(T-) = b/2 (conservation, x = 40 km)", bN / mp.pi * u_rss(mp.mpf(40000) / L, mp.mpf(1) - mp.mpf(10)**-12), bN / 2, tol=1e-6)

# ── 4. Why EV reaches digamma and diffusion does not ─────────────────────────
th, X_ = mp.mpf("0.3"), mp.mpf("1.7")
ev = mp.quad(lambda s: mp.sin(X_ * s) * mp.exp(-th * s) / (-mp.expm1(-s)) if s > 0 else X_, mp.linspace(0, 150, 151))
okn("EV: int_0^inf sin(X s) e^{-theta s}/(1 - e^{-s}) ds = Im psi(theta + i X)", ev, mp.im(mp.digamma(mp.mpc(th, X_))), tol=1e-10)
t_form = mp.mpf(1) / 2 * mp.quad(lambda s: mp.sin(X_ * mp.sqrt(s)) * mp.exp(-th * s) / (-mp.expm1(-s)), [0, 1, 5, 20, 60, 250])
okn("Diffusion: Theta = (1/2) int_0^inf sin(X sqrt(s)) e^{-theta s}/(1 - e^{-s}) ds", t_form, Theta(th, X_), tol=1e-8)

# ── 5. Same integral expanded in powers of X (Hurwitz zeta, EV and diffusion) ─
hz_dif = mp.sqrt(mp.pi) / 4 * X_ * mp.nsum(lambda p: (-X_**2 / 4)**p / mp.factorial(p) * mp.zeta(p + 1.5, th), [0, mp.inf])
okn("Theta = (sqrt(pi)/4) X sum_p (-X^2/4)^p/p! zeta(p + 3/2, theta)", hz_dif, Theta(th, X_), tol=1e-10)
X_small = mp.mpf("0.2")
hz_ev = mp.nsum(lambda p: (-1)**p * X_small**(2 * p + 1) * mp.zeta(2 * p + 2, th), [0, mp.inf])
okn("EV: Im psi(theta + i X) = sum_p (-1)^p X^{2p+1} zeta(2p + 2, theta), X < theta", hz_ev, mp.im(mp.digamma(mp.mpc(th, X_small))), tol=1e-10)
ok("Gamma(p + 3/2)/(2p + 1)! = sqrt(pi)/(2^{2p+1} p!) (p = 0..6)",
   sum(abs(sp.gamma(n + sp.Rational(3, 2)) / sp.factorial(2 * n + 1) - sp.sqrt(sp.pi) / (2**(2 * n + 1) * sp.factorial(n))) for n in range(7)))
print(f"  length scale sqrt(kappa T) = {float(L) / 1e3:.1f} km at the single-dike Krafla values")
