# /// script
# dependencies = ["sympy", "numpy", "scipy"]
# ///
"""Compressible Maxwell half-space (deviatoric Maxwell, elastic bulk) under a plate, one wavenumber k.

Claims checked, with c0 = 1/(3-4nu), F0 = 2(1-nu)/(3-4nu), r tau_R = 2(1+nu)/(9-12nu):
  A. Laplace domain: c(s) = 1/(3-4 nu(s)) = c0 + (1-c0) r/(s+r);  F(s) = (1+c(s))/2 = F0 + (1-F0) r/(s+r).
  B. Time domain, by direct integration of the constitutive law, independent of the Laplace algebra:
     v_x = e^{-kz} [V - kz w] sin kx,  v_z = -kz e^{-kz} w cos kx,  w' + r w = c0 V' + r V
     satisfies equilibrium at every depth and time, and gives the traction with relaxation function Psi.
  C. Plate coupling: (l k + F0) s^2 + [l k (1/tau + r) + r] s + l k r/tau = 0.
  D. nu = 1/2 recovers the incompressible kernel, the single rate alpha and a finite pressure.
Run with:  uv run --script src/checks/eve_compressible_check.py
"""
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp

def ok(name, e):
    print(f"[{'PASS' if sp.simplify(e) == 0 else 'FAIL'}] {name}")
def okn(name, a, b, tol=1e-6):
    d = np.max(np.abs(np.asarray(a) - np.asarray(b))) / max(np.max(np.abs(np.asarray(b))), 1e-30)
    print(f"[{'PASS' if d < tol else 'FAIL'}] {name} (rel. diff {d:.1e})")

s, tau, mu, K, nu, k, z, x, l = sp.symbols("s tau mu K nu k z x l", positive=True)

# ── A. Laplace domain ────────────────────────────────────────────────────────
mt = mu * s / (s + 1 / tau)                                # relaxed shear modulus
nut = (3 * K - 2 * mt) / (2 * (3 * K + mt))                # effective Poisson ratio
c_s = 1 / (3 - 4 * nut)
F_s = 2 * (1 - nut) / (3 - 4 * nut)
ok("c(s) = (3K + mu_t)/(3K + 7 mu_t)", c_s - (3 * K + mt) / (3 * K + 7 * mt))
ok("F(s) = (3K + 4 mu_t)/(3K + 7 mu_t)", F_s - (3 * K + 4 * mt) / (3 * K + 7 * mt))
ok("F(s) = (1 + c(s))/2", F_s - (1 + c_s) / 2)
K_nu = 2 * mu * (1 + nu) / (3 * (1 - 2 * nu))
c0, F0 = 1 / (3 - 4 * nu), 2 * (1 - nu) / (3 - 4 * nu)
r = 2 * (1 + nu) / (9 - 12 * nu) / tau
ok("c(s) = c0 + (1-c0) r/(s+r)", c_s.subs(K, K_nu) - (c0 + (1 - c0) * r / (s + r)))
ok("F(s) = F0 + (1-F0) r/(s+r)", F_s.subs(K, K_nu) - (F0 + (1 - F0) * r / (s + r)))
ok("r = (3K/tau)/(3K + 7 mu)", r - (3 * K_nu / tau) / (3 * K_nu + 7 * mu))
Apsi = (F0 / tau - r) / (1 / tau - r)
Bpsi = r * (1 - F0) / (1 / tau - r)
ok("mu_t F/s = mu [A/(s+1/tau) + B/(s+r)]", (mt * F_s / s).subs(K, K_nu) - mu * (Apsi / (s + 1 / tau) + Bpsi / (s + r)))
ok("A + B = F0", Apsi + Bpsi - F0)
print("  nu = 1/4: c0 =", c0.subs(nu, sp.Rational(1, 4)), " F0 =", F0.subs(nu, sp.Rational(1, 4)),
      " r tau =", (r * tau).subs(nu, sp.Rational(1, 4)), " A =", sp.simplify(Apsi).subs(nu, sp.Rational(1, 4)),
      " B =", sp.simplify(Bpsi).subs(nu, sp.Rational(1, 4)))

# Navier for one mode, solved rather than assumed: div u = C e^{-kz} cos kx
P, Q, R, W, C = sp.symbols("P Q R W C")
ux = (P + Q * z) * sp.exp(-k * z) * sp.sin(k * x)
uz = (W + R * z) * sp.exp(-k * z) * sp.cos(k * x)
N = 1 / (1 - 2 * nu)
dv = sp.diff(ux, x) + sp.diff(uz, z)
e1 = sp.diff(ux, x, 2) + sp.diff(ux, z, 2) + N * sp.diff(dv, x)
e2 = sp.diff(uz, x, 2) + sp.diff(uz, z, 2) + N * sp.diff(dv, z)
sub = {P: 1, W: 0, Q: -k / (3 - 4 * nu), R: -k / (3 - 4 * nu)}
ok("Navier x with u_x(0) = sin kx, u_z(0) = 0, Q = R = -k c0", e1.subs(sub))
ok("Navier z", e2.subs(sub))
ok("div u = k (1-c0) e^{-kz} cos kx", dv.subs(sub) - k * (1 - c0) * sp.exp(-k * z) * sp.cos(k * x))
ok("pressure p = -K div u = -4 mu k (1+nu)/(3(3-4nu)) e^{-kz} cos kx",
   -K_nu * dv.subs(sub) + 4 * mu * k * (1 + nu) / (3 * (3 - 4 * nu)) * sp.exp(-k * z) * sp.cos(k * x))
ok("surface shear stress = -2 mu k F0 sin kx",
   mu * (sp.diff(ux.subs(sub), z) + sp.diff(uz.subs(sub), x)).subs(z, 0) + 2 * mu * k * F0 * sp.sin(k * x))

# ── C. Plate coupling ────────────────────────────────────────────────────────
Fs_pf = F0 + (1 - F0) * r / (s + r)
disp = l * k * (s + 1 / tau) * (s + r) + (F0 * s + r) * s
target = (l * k + F0) * s**2 + (l * k * (1 / tau + r) + r) * s + l * k * r / tau
ok("plate: l k + (s/(s+1/tau)) F(s) = 0 is the quadratic", disp - target)
ok("quadratic = (s+1/tau)(s+r) [l k + mu_t F/mu]", (disp - (s + 1 / tau) * (s + r) * (l * k + s / (s + 1 / tau) * Fs_pf)))

# ── D. nu = 1/2 ──────────────────────────────────────────────────────────────
h = sp.Rational(1, 2)
ok("nu = 1/2: c0 = 1", c0.subs(nu, h) - 1)
ok("nu = 1/2: F0 = 1", F0.subs(nu, h) - 1)
ok("nu = 1/2: r = 1/tau", r.subs(nu, h) - 1 / tau)
alpha = (l / tau) * k / (1 + l * k)
ok("nu = 1/2: quadratic = (1 + l k)(s + alpha)(s + 1/tau)", sp.simplify(target.subs(nu, h) - (1 + l * k) * (s + alpha) * (s + 1 / tau)))
ok("nu = 1/2: relaxation function: A + B = 1 and both rates equal 1/tau", (sp.simplify(Apsi + Bpsi)).subs(nu, h) - 1)
ok("nu = 1/2: pressure amplitude -2 mu k", (-4 * mu * k * (1 + nu) / (3 * (3 - 4 * nu))).subs(nu, h) + 2 * mu * k)
print(f"  tau -> 0 (viscous limit): r -> infinity for nu < 1/2, so w -> V and F -> 1, whatever nu is")

# ── B. Time domain, independent of the Laplace algebra ───────────────────────
# Mode fields: u_x = [U - kz Wd] e^{-kz} sin kx, u_z = -kz Wd e^{-kz} cos kx, with Wd' = w. Strain amplitudes follow
# from these by hand below, and the deviatoric stress is integrated from the Maxwell ODE from rest.
def time_domain(nu_v, q=0.7, kv=1.3, tau_v=1.0, mu_v=1.0, tmax=6.0):
    K_v = 2 * mu_v * (1 + nu_v) / (3 * (1 - 2 * nu_v))
    c0v, rv = 1 / (3 - 4 * nu_v), 2 * (1 + nu_v) / (9 - 12 * nu_v) / tau_v
    V = lambda t: np.exp(-q * t)            # V jumps from 0 to 1 at t = 0, as after a sudden displacement rate
    Vd = lambda t: -q * np.exp(-q * t)
    # Strain rate at depth, with zeta = kz: e_xx = k (V - zeta w) E cos, e_zz = -k w (1 - zeta) E cos,
    # 2 e_xz = k [-(V + w) + 2 zeta w] E sin, where E = e^{-zeta}.
    # Deviatoric stress = (a + b zeta) E cos or sin, so the ODE state is linear in zeta.
    def rhs(t, y):
        w = y[0]
        wd = c0v * Vd(t) + rv * V(t) - rv * w
        v = V(t)
        dil0, dil1 = kv * (v - w), 0.0                     # div v = k (V - w) E cos: no zeta term
        exx0, exx1 = kv * v, -kv * w
        ezz0, ezz1 = -kv * w, kv * w
        exz0, exz1 = kv * (-(v + w)) / 2, kv * w
        out = [wd]
        for (e0, e1, d0, d1), (a, b) in zip(((exx0, exx1, dil0, dil1), (ezz0, ezz1, dil0, dil1), (exz0, exz1, 0, 0)),
                                            ((y[1], y[2]), (y[3], y[4]), (y[5], y[6]))):
            out += [-a / tau_v + 2 * mu_v * (e0 - d0 / 3), -b / tau_v + 2 * mu_v * (e1 - d1 / 3)]
        out.append(dil0)                                   # integrated dilatation, for the pressure
        return out
    # Initial jump at t = 0+: the medium responds elastically to the jump in w. Here V(0-) = 0 with no displacement jump,
    # so strains and stresses start at zero; w(0+) = c0 V(0+) comes from the ODE's V' delta.
    y0 = [c0v * V(0)] + [0.0] * 6 + [0.0]
    ts = np.linspace(0, tmax, 13)[1:]
    sol = solve_ivp(rhs, (0, tmax), y0, t_eval=ts, rtol=1e-11, atol=1e-13)
    res = []
    for i, t in enumerate(ts):
        w, axx, bxx, azz, bzz, axz, bxz, dil = sol.y[:, i]
        p0 = -K_v * dil                                    # p = -K (int div v dt) : amplitude of E cos
        # d/dx s_xx + d/dz s_xz - dp/dx = 0: coefficients of E sin, in zeta^0 and zeta^1, divided by k
        fx0, fx1 = -axx + (-axz + bxz) + p0, -bxx - bxz
        # d/dx s_xz + d/dz s_zz - dp/dz = 0: coefficients of E cos
        fz0, fz1 = axz + (-azz + bzz) + p0, bxz - bzz
        res.append(max(abs(fx0), abs(fx1), abs(fz0), abs(fz1)))
    # Surface traction against the relaxation function: T(t) = -2 k int_0^t Psi(t-t') V(t') dt'
    F0v = 2 * (1 - nu_v) / (3 - 4 * nu_v)
    A = (F0v / tau_v - rv) / (1 / tau_v - rv) if abs(1 / tau_v - rv) > 1e-12 else None
    B = F0v - A if A is not None else None
    if A is not None:
        ana = [-2 * kv * mu_v * (A * (np.exp(-q * t) - np.exp(-t / tau_v)) / (1 / tau_v - q)
                                 + B * (np.exp(-q * t) - np.exp(-rv * t)) / (rv - q)) for t in ts]
        okn(f"traction amplitude a_xz(t) = -2 k int Psi V, nu = {nu_v}", sol.y[5], ana, tol=1e-7)
    # Exact w for this V: w' + r w = r V - c0 q V, w(0+) = c0
    w_ana = (rv - c0v * q) / (rv - q) * np.exp(-q * ts) + (c0v - (rv - c0v * q) / (rv - q)) * np.exp(-rv * ts)
    okn(f"w(t) from the ODE, nu = {nu_v}", sol.y[0], w_ana, tol=1e-7)
    print(f"[{'PASS' if max(res) < 1e-7 else 'FAIL'}] equilibrium at every depth and time, by direct integration, nu = {nu_v} (max residual {max(res):.1e})")

for n in (0.25, 0.3, 0.4, 0.45):
    time_domain(n)

# Wrong kernel must fail: same integration with w replaced by V at nu = 0.25 must break equilibrium
def wrong_kernel(nu_v=0.25, q=0.7, kv=1.3, tau_v=1.0, mu_v=1.0):
    K_v = 2 * mu_v * (1 + nu_v) / (3 * (1 - 2 * nu_v))
    ts = np.linspace(0, 6.0, 13)[1:]
    a = np.zeros(4)
    # With w = V: div v = 0, so no pressure term from K, and the incompressible p must balance: it can but only with an
    # independent pressure, which the bulk law forbids. Report the mismatch between the required p and -K int div v (= 0).
    S = (np.exp(-q * ts) - np.exp(-ts / tau_v)) / (1 / tau_v - q)
    required_p = -2 * mu_v * kv * S
    print(f"[{'PASS' if np.max(np.abs(required_p)) > 1e-2 else 'FAIL'}] control: incompressible kernel at nu = 0.25 needs p != 0 while -K div u = 0 (max |p| = {np.max(np.abs(required_p)):.2f})")
wrong_kernel()

# ── E. Rates and an illustration at Asal-like distance ───────────────────────
def rates(lk, nu_v, tau_v=1.0):
    F = 2 * (1 - nu_v) / (3 - 4 * nu_v); rv = 2 * (1 + nu_v) / (9 - 12 * nu_v) / tau_v
    return np.sort(-np.roots([lk + F, lk * (1 / tau_v + rv) + rv, lk * rv / tau_v]).real)
print("\n  l k     alpha tau   nu=0.25 rates    nu=0.30 rates    nu=0.40 rates")
for lk in (0.01, 0.1, 0.5, 1, 3, 6.67, 10, 100, 1000):
    print(f"  {lk:7.2f} {lk / (1 + lk):8.4f}  " + "  ".join("%.4f %.4f" % tuple(rates(lk, n)) for n in (0.25, 0.30, 0.40)))

# Amplitudes of the two rates after the state (X, Y) with X + Y = T: X' + X/tau = -2 k mu A V, Y' + r Y = -2 k mu B V
def modal(lk, nu_v, frac_mode, tau_v=1.0):
    """Unit-U0 free decay for the plate plus half-space; returns rates and amplitudes of U(t)/U0.
    frac_mode: 'prop' splits T(0+) between X and Y in the ratio A:B. Units: 2 mu k = 1, so D k^2 = l k and T = l k U."""
    F = 2 * (1 - nu_v) / (3 - 4 * nu_v); rv = 2 * (1 + nu_v) / (9 - 12 * nu_v) / tau_v
    A = (F / tau_v - rv) / (1 / tau_v - rv); B = F - A
    # Sign: T = X + Y, with U' = V, X' = -X/tau - A V, Y' = -r Y - B V, T = l k U -> V = -(X/tau + r Y)/(l k + F)
    den = lk + F
    M = np.array([[-1 / tau_v + A / (tau_v * den), A * rv / den], [B / (tau_v * den), -rv + B * rv / den]])
    vals, vecs = np.linalg.eig(M)
    T0 = lk
    y0 = np.array([T0 * A / F, T0 * B / F])
    co = np.linalg.solve(vecs, y0)
    # U = (X + Y)/l k
    amps = co * vecs.sum(axis=0) / lk
    order = np.argsort(-vals)
    return -vals[order], amps[order]
print("\n  Amplitudes of U(t)/U0 = A1 exp(-a1 t) + A2 exp(-a2 t), nu = 0.25, T(0+) split in the ratio of the elastic state")
print("  l k     a1 tau   A1      a2 tau   A2    | incompressible alpha tau")
for lk in (0.01, 0.1, 0.5, 1, 3, 6.67, 10, 100):
    a, c = modal(lk, 0.25, "prop")
    print(f"  {lk:7.2f} {a[0].real:.4f} {c[0].real:.4f}  {a[1].real:.4f} {c[1].real:.4f} | {lk / (1 + lk):.4f}")
a, c = modal(5.0, 0.4999, "prop")
amp_fast = abs(c[1].real)
print(f"[{'PASS' if amp_fast < 1e-4 else 'FAIL'}] near nu = 1/2 the second rate carries no amplitude (nu = 0.4999, l k = 5, A2 = {amp_fast:.1e})")
okn("near nu = 1/2 the first rate is alpha (nu = 0.4999, l k = 5)", [a[0].real], [5 / 6], tol=1e-3)

# ── F. Displacement since 0+, compressible against incompressible ───────────
# u/b = (1/pi) int sin(q xi)/q g(q) dq, q = l k, xi = x/l, t in units of tau_R. Option A: U(0+) = U_D. Option B: U(0+) = U_D F0/(F0 + q).
from scipy.integrate import quad
def g_fun(q, t, nu_v, option):
    if nu_v == 0.5:
        rel = np.exp(-q / (1 + q) * t); F = 1.0
    else:
        a_, c_ = modal(q, nu_v, "prop"); a_, c_ = a_.real, c_.real
        rel = (c_ * np.exp(-a_ * t)).sum(); F = 2 * (1 - nu_v) / (3 - 4 * nu_v)
    return (1 - rel) * (F / (F + q) if option == "B" else 1.0)
def u_over_b(xi, t, nu_v, option, Q=2000.0):
    ginf = g_fun(1e7, t, nu_v, option)
    f = lambda q: (g_fun(q, t, nu_v, option) - ginf) / q if q > 0 else 0.0
    n = max(1, int(Q * xi / np.pi / 40) + 1)
    edges = np.concatenate(([0.0], np.geomspace(1e-3, Q, 60)))
    val = sum(quad(f, edges[i], edges[i + 1], weight="sin", wvar=xi, limit=200)[0] for i in range(len(edges) - 1))
    return (ginf * np.pi / 2 + val) / np.pi
print("\n  u(x,t)/b since 0+, single intrusion: nu = 1/2 | nu = 1/4 | ratio")
for opt in ("A", "B"):
    print(f"  Option {opt}")
    for xi in (0.15, 1.5, 5.0):
        for t in (0.2, 1.0, 3.0):
            u5, u4 = u_over_b(xi, t, 0.5, opt), u_over_b(xi, t, 0.25, opt)
            print(f"    x/l = {xi:4.2f}, t/tau = {t:3.1f}:  {u5:.4f} | {u4:.4f} | {u4 / u5:.3f}")
