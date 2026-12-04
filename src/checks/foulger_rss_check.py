# /// script
# dependencies = ["sympy", "mpmath"]
# ///
"""Run with:  uv run --script src/checks/foulger_rss_check.py

RSS (periodic sum of intrusions) of the Foulger et al. (1992) diffusion model.

STEP (one dike, full opening b, flank x > 0):
    u_F(x,t) = (b/2) erfc(x / (2 sqrt(kappa t))),   v_F = du_F/dt
RSS: v_R(x,tau) = sum_{n>=0} v_F(x, tau + nT), T = b/V.
Claimed closed forms, w_m = 2 pi m/T, q_m = sqrt(w_m/(2 kappa)):
    v_R = (b/2T) [1 + 2 sum_{m>=1} e^{-q_m x} cos(w_m tau - q_m x)]
    du_R(tau_i -> tau_f) = (b/2T) [(tau_f - tau_i)
          + sum_{m>=1} (2/w_m) e^{-q_m x} (sin(w_m tau_f - q_m x) - sin(w_m tau_i - q_m x))]
"""
import sympy as sp
import mpmath as mp

ok = lambda name, e: print(f"[{'PASS' if sp.simplify(e) == 0 else 'FAIL'}] {name}")

x, t, kap, b, s, T, tau = sp.symbols("x t kappa b s T tau", positive=True)
uF = b / 2 * sp.erfc(x / (2 * sp.sqrt(kap * t)))
vF = sp.diff(uF, t)

# 1. STEP solves the diffusion problem with the dike wall held at b/2
ok("u_t = kappa u_xx", sp.diff(uF, t) - kap * sp.diff(uF, x, 2))
ok("u(0+, t) = b/2", sp.limit(uF, x, 0) - b / 2)
ok("u(x>0, 0+) = 0", sp.limit(uF, t, 0, "+"))
ok("v_F = b x/(4 sqrt(pi kappa)) t^{-3/2} e^{-x^2/(4 kappa t)} (code get_v_foulger)",
   vF - b * x / (4 * sp.sqrt(sp.pi * kap)) * t**sp.Rational(-3, 2) * sp.exp(-x**2 / (4 * kap * t)))

# 2. Laplace transform of the STEP velocity: L[v_F](s) = (b/2) exp(-x sqrt(s/kappa))
L = sp.laplace_transform(vF, t, s, noconds=True)
ok("L[v_F](s) = (b/2) exp(-x sqrt(s/kappa))", sp.simplify(L - b / 2 * sp.exp(-x * sp.sqrt(s / kap))))

# 3. sqrt(i w / kappa) = (1+i) sqrt(w/(2 kappa))
w = sp.symbols("omega", positive=True)
ok("((1+i) q)^2 = i w/kappa, Re > 0 (principal root)",
   sp.expand(((1 + sp.I) * sp.sqrt(w / (2 * kap)))**2 - sp.I * w / kap))

# 4. Real form of the pair m, -m of the time-Fourier series
q = sp.symbols("q", positive=True)
pair = sp.exp(-(1 + sp.I) * q * x + sp.I * w * tau) + sp.exp(-(1 - sp.I) * q * x - sp.I * w * tau)
ok("c_m e^{i w tau} + c_-m e^{-i w tau} = 2 e^{-qx} cos(w tau - q x)",
   sp.simplify(sp.expand_complex(pair) - 2 * sp.exp(-q * x) * sp.cos(w * tau - q * x)))

# 5. Displacement is the tau-integral of the velocity series, term by term
ti, tf = sp.symbols("tau_i tau_f", positive=True)
ok("int_{ti}^{tf} 2 e^{-qx} cos(w tau - qx) dtau = (2/w) e^{-qx}[sin(w tf - qx) - sin(w ti - qx)]",
   sp.integrate(2 * sp.exp(-q * x) * sp.cos(w * tau - q * x), (tau, ti, tf))
   - 2 / w * sp.exp(-q * x) * (sp.sin(w * tf - q * x) - sp.sin(w * ti - q * x)))

# 6. Numerics: direct sum over past dikes vs the Fourier series (Krafla joint-fit values)
mp.mp.dps = 30
yr = mp.mpf(365 * 24 * 3600)
kN, bN, V = mp.mpf("2.70"), mp.mpf("2.81"), mp.mpf("0.018") / yr
TN = bN / V
vF_num = lambda X, tt: bN * X / (4 * mp.sqrt(mp.pi * kN)) * tt**-1.5 * mp.exp(-X**2 / (4 * kN * tt))
uF_num = lambda X, tt: bN / 2 * mp.erfc(X / (2 * mp.sqrt(kN * tt)))

N0 = 200
def tail(X, ta, p):
    # sum_{n>=N0} (ta+nT)^{-p} e^{-c/(ta+nT)}, c = X^2/(4 kappa), by expanding the exponential:
    # sum_j (-c)^j/j! T^{-(p+j)} zeta(p+j, N0 + ta/T)  (Hurwitz zeta; c/(N0 T) << 1)
    c = X**2 / (4 * kN)
    return mp.nsum(lambda j: (-c)**j / mp.factorial(j) * TN**(-(p + j)) * mp.zeta(p + j, N0 + ta / TN), [0, mp.inf])

def v_direct(X, ta):
    head = mp.fsum(vF_num(X, ta + n * TN) for n in range(N0))
    return head + bN * X / (4 * mp.sqrt(mp.pi * kN)) * tail(X, ta, mp.mpf(3) / 2)

def v_series(X, ta, M=None):
    M = M or int((45 / X)**2 * kN * TN / mp.pi) + 50   # e^{-q_M x} < e^{-45}
    s_ = mp.mpf(1)
    for m in range(1, M + 1):
        wm = 2 * mp.pi * m / TN
        qm = mp.sqrt(wm / (2 * kN))
        s_ += 2 * mp.exp(-qm * X) * mp.cos(wm * ta - qm * X)
    return bN / (2 * TN) * s_

def du_direct(X, a_, b_):
    # du over [a_, b_] = int v dtau; integrate the exact direct-sum velocity
    return mp.quad(lambda ta: v_direct(X, ta), [a_, b_])

def du_series(X, a_, b_, M=None):
    M = M or int((45 / X)**2 * kN * TN / mp.pi) + 50
    s_ = b_ - a_
    for m in range(1, M + 1):
        wm = 2 * mp.pi * m / TN
        qm = mp.sqrt(wm / (2 * kN))
        s_ += 2 / wm * mp.exp(-qm * X) * (mp.sin(wm * b_ - qm * X) - mp.sin(wm * a_ - qm * X))
    return bN / (2 * TN) * s_

print(f"  T = b/V = {float(TN / yr):.1f} yr, skin depth of m=1: {float(mp.sqrt(kN * TN / mp.pi)) / 1e3:.1f} km")
worst = 0
for Xkm in (5, 10, 40, 120):
    for frac in (0.05, 0.3, 0.8):
        X, ta = mp.mpf(Xkm) * 1000, frac * TN
        d, f = v_direct(X, ta), v_series(X, ta)
        worst = max(worst, abs(d - f) / abs(d))
        print(f"  x={Xkm:4d} km tau={frac:.2f}T  v_direct={float(d*yr*1e3):9.4f}  v_series={float(f*yr*1e3):9.4f} mm/yr")
print(f"[{'PASS' if worst < 1e-6 else 'FAIL'}] velocity: direct sum = Fourier series (max rel. diff {float(worst):.1e})")

worst = 0
for Xkm in (5, 10, 40):
    X = mp.mpf(Xkm) * 1000
    a_, b_ = 12 * yr, 17 * yr
    d, f = du_direct(X, a_, b_), du_series(X, a_, b_)
    worst = max(worst, abs(d - f) / abs(d))
    print(f"  x={Xkm:4d} km, 1987->1992: du_direct={float(d*1e3):8.3f}  du_series={float(f*1e3):8.3f} mm,"
          f"  single dike={float((uF_num(X, b_) - uF_num(X, a_))*1e3):8.3f} mm")
print(f"[{'PASS' if worst < 1e-6 else 'FAIL'}] displacement: direct sum = Fourier series (max rel. diff {float(worst):.1e})")

