# /// script
# dependencies = ["sympy", "mpmath"]
# ///
"""Run with:  uv run --script src/checks/hofton1995_infinite_medium_check.py

Step 3 of Hofton, Rundle & Foulger (1995): infinite elastic-gravitational medium,
G0 = 0 (their eq. 3), z positive DOWN, g along +z:

    lap(u) + beta grad(div u) + eta grad(u_z) - eta e_z div(u) = 0,
    beta = 1/(1-2 sigma),  eta = rho g / mu  (NOT the viscosity).

Expansion (their eqs. 4-7) for one (k, m):  u = W(z) P + U(z) B + V(z) C, with
Y = J_m(kr) e^{i m theta}, P = Y e_z, B = (1/k) grad_h Y, C = (1/k) grad_h Y x e_z.
Only grad_h^2 Y = -k^2 Y is used, so a horizontal plane wave Y = exp(i(k1 x + k2 y)),
k1^2 + k2^2 = k^2, gives the same ODEs (Bessel modes are superpositions of these).
"""
import sympy as sp

def ok(name, e):
    print(f"[{'PASS' if sp.simplify(e) == 0 else 'FAIL'}] {name}")

# numeric check at several parameter sets (sympy cannot always simplify nested roots)
NUM = [dict(k=2.0, eta=0.7, sigma=0.25), dict(k=0.3, eta=0.05, sigma=0.3),
       dict(k=5.0, eta=3.0, sigma=0.1), dict(k=1.0, eta=0.2, sigma=0.45)]
def okn(name, e, tol=1e-10):
    err = max(abs(complex(sp.N(e.subs({sp.Symbol(n, positive=True): v for n, v in d.items()}))))
              for d in NUM)
    print(f"[{'PASS' if err < tol else 'FAIL'}] {name}  (max |err| = {err:.1e})")

x, y, z = sp.symbols("x y z", real=True)
k, eta, sig, g, rho, mu, lam = sp.symbols("k eta sigma g rho mu lambda", positive=True)
th = sp.symbols("theta", real=True)
k1, k2 = k * sp.cos(th), k * sp.sin(th)
beta = 1 / (1 - 2 * sig)
zeta = (1 - 2 * sig) / (2 * (1 - sig))

W, U, V = (sp.Function(n)(z) for n in "WUV")
Y = sp.exp(sp.I * (k1 * x + k2 * y))
P = sp.Matrix([0, 0, Y])
B = sp.Matrix([sp.diff(Y, x), sp.diff(Y, y), 0]) / k
C = sp.Matrix([sp.diff(Y, y), -sp.diff(Y, x), 0]) / k      # (1/k) grad_h Y x e_z
u = W * P + U * B + V * C

X = (x, y, z)
div = lambda v: sum(sp.diff(v[i], X[i]) for i in range(3))
grad = lambda f: sp.Matrix([sp.diff(f, xi) for xi in X])
lap = lambda v: sp.Matrix([sum(sp.diff(v[i], xi, 2) for xi in X) for i in range(3)])
ez = sp.Matrix([0, 0, 1])

L = lap(u) + beta * grad(div(u)) + eta * grad(u[2]) - eta * ez * div(u)

# 0. Basics used in the note's section 2:
#    (i) J_m(kr) e^{im theta} is an eigenfunction of the horizontal Laplacian, eigenvalue -k^2
r_, rr = sp.symbols("r", positive=True), sp.symbols("rr", positive=True)
m_ = sp.Symbol("m", integer=True, nonnegative=True)
Ym = sp.besselj(m_, k * r_) * sp.exp(sp.I * m_ * th)
lap_polar = sp.diff(Ym, r_, 2) + sp.diff(Ym, r_) / r_ + sp.diff(Ym, th, 2) / r_**2
for mv in (0, 1, 2, 3):
    ok(f"lap_h(J_{mv}(kr) e^(i{mv} theta)) = -k^2 J_{mv} e^(i{mv} theta)",
       (lap_polar + k**2 * Ym).subs(m_, mv).doit())
#    (ii) J_m(kr) e^{im theta} = (1/(2 pi i^m)) int_0^{2pi} e^{i k r cos(phi - theta)} e^{i m phi} dphi
#         (a ring of plane waves, all with |k| = k, directions phi)
import mpmath as mpm
for mv, kv, rv, tv in ((0, 1.3, 2.1, 0.4), (1, 0.7, 3.3, 1.1), (2, 2.0, 1.7, -0.6), (3, 1.1, 4.0, 2.5)):
    ring = mpm.quad(lambda ph: mpm.e**(1j * kv * rv * mpm.cos(ph - tv)) * mpm.e**(1j * mv * ph),
                    [0, 2 * mpm.pi]) / (2 * mpm.pi * 1j**mv)
    err = float(abs(ring - mpm.besselj(mv, kv * rv) * mpm.e**(1j * mv * tv)))
    print(f"[{'PASS' if err < 1e-12 else 'FAIL'}] Jacobi-Anger ring of plane waves, m={mv}  (|err| = {err:.1e})")

# 1. Harmonics are orthogonal; project L on P, B, C (|P|^2 = |B|^2 = |C|^2 = |Y|^2)
inner = lambda a, b_: sp.simplify(sum(a[i] * sp.conjugate(b_[i]) for i in range(3)) / (Y * sp.conjugate(Y)))
ok("P.B = 0", inner(P, B)); ok("P.C = 0", inner(P, C)); ok("B.C = 0", inner(B, C))
ok("|B| = |C| = |P|", inner(B, B) - 1 + inner(C, C) - 1)
EP, EB, EC = (sp.expand(sp.simplify(inner(L, h))) for h in (P, B, C))
d = lambda f, n=1: sp.diff(f, z, n)
ok("P-eq: (1+beta) W'' - k^2 W - beta k U' + eta k U",
   EP - ((1 + beta) * d(W, 2) - k**2 * W - beta * k * d(U) + eta * k * U))
ok("B-eq: U'' - (1+beta) k^2 U + beta k W' + eta k W",
   EB - (d(U, 2) - (1 + beta) * k**2 * U + beta * k * d(W) + eta * k * W))
ok("C-eq: V'' - k^2 V  (no gravity, no coupling)", EC - (d(V, 2) - k**2 * V))

# 2. Characteristic equation: U = e^{a z}, W = p e^{a z}
a, p = sp.symbols("a p")
sub = {W: p * sp.exp(a * z), U: sp.exp(a * z)}
rP = sp.simplify(EP.subs(sub).doit() / sp.exp(a * z))
rB = sp.simplify(EB.subs(sub).doit() / sp.exp(a * z))
M = sp.Matrix([[sp.diff(rP, p), rP.subs(p, 0)], [sp.diff(rB, p), rB.subs(p, 0)]])
det = sp.factor(sp.simplify(M.det()))
a1sq, a2sq = k**2 + k * eta * sp.sqrt(zeta), k**2 - k * eta * sp.sqrt(zeta)
ok("det M = c (a^2 - k^2 - k eta sqrt(zeta)) (a^2 - k^2 + k eta sqrt(zeta))  [eqs. 9-11]",
   sp.simplify(det / ((a**2 - a1sq) * (a**2 - a2sq))).diff(a))
print("    det prefactor c =", sp.simplify(det / ((a**2 - a1sq) * (a**2 - a2sq))))

# 3. Eigenvector p(a) = W/U from the B-equation (valid for each root)
p_of_a = sp.solve(rB, p)[0]
print("    p(a) from B-eq:", sp.simplify(p_of_a))
p_from_P = sp.solve(rP, p)[0]
s = sp.sqrt(zeta)
# Compact form: p(a) = [(1-zeta) k - eps eta zeta^{3/2}] / [(1-zeta) a + zeta eta],
# eps = +1 for the a1 family, -1 for the a2 family, a the SIGNED root.
p_compact = lambda aa, eps: ((1 - zeta) * k - eps * eta * zeta**sp.Rational(3, 2)) / ((1 - zeta) * aa + zeta * eta)
# Printed eq. 12 (checked on a 300-dpi render): p_j^pm = pm1 - k eta sqrt(zeta)/(a_j + k) (1 + sqrt zeta)/(a_j - k sqrt zeta)
p_printed = lambda aj, sgn: sgn - k * eta * s / (aj + k) * (1 + s) / (aj - k * s)
for lab, asq, eps in (("a1", a1sq, 1), ("a2", a2sq, -1)):
    aj = sp.sqrt(asq)
    for sgn in (1, -1):
        tag = f"{'+' if sgn > 0 else '-'}{lab}"
        okn(f"P-eq and B-eq give same p for a = {tag}", (p_of_a - p_from_P).subs(a, sgn * aj))
        okn(f"compact p(a) for a = {tag}", p_of_a.subs(a, sgn * aj) - p_compact(sgn * aj, eps))
        d = p_of_a.subs(a, sgn * aj) - p_printed(aj, sgn)
        err = max(abs(complex(sp.N(d.subs({k: v["k"], eta: v["eta"], sig: v["sigma"]})))) for v in NUM)
        print(f"    printed eq. 12 for p_{lab[1]}^{'+' if sgn > 0 else '-'}: "
              f"{'matches' if err < 1e-10 else 'DOES NOT match'} the ODE (max |err| = {err:.1e})")

# 4. Non-gravitational limit eta -> 0: double root a = +-k, eigenvector p = +-1,
#    and the second solution z e^{kz}
ok("eta=0: p(+k) = +1", p_of_a.subs(eta, 0).subs(a, k) - 1)
ok("eta=0: p(-k) = -1", p_of_a.subs(eta, 0).subs(a, -k) + 1)
c = sp.symbols("c")
E0P, E0B = EP.subs(eta, 0), EB.subs(eta, 0)
trial = {U: z * sp.exp(k * z), W: (z + c / k) * sp.exp(k * z)}
csol = sp.solve(sp.simplify(E0B.subs(trial).doit() / sp.exp(k * z)), c)
print("    eta=0 second solution: U = z e^{kz}, W = (z + c/k) e^{kz}, c =", sp.simplify(csol[0]))
ok("  ... and it solves the P-eq too",
   sp.simplify(E0P.subs(trial).doit().subs(c, csol[0]) / sp.exp(k * z)))
ok("  c = -(3 - 4 sigma)", csol[0] + (3 - 4 * sig))
trialm = {U: z * sp.exp(-k * z), W: -(z + (3 - 4 * sig) / k) * sp.exp(-k * z)}
ok("eta=0 decaying partner: U = z e^{-kz}, W = -(z + (3-4 sigma)/k) e^{-kz}  (P-eq)",
   sp.simplify(E0P.subs(trialm).doit() / sp.exp(-k * z)))
ok("  (B-eq)", sp.simplify(E0B.subs(trialm).doit() / sp.exp(-k * z)))

# 5. The two-root basis degenerates as eta -> 0: the factor k in eq. 8 does not
#    rescue it; z e^{kz} comes from the difference quotient (B, D ~ 1/(a1 - a2)).
ep = sp.symbols("epsilon", positive=True)
e1, e2 = sp.sqrt(a1sq), sp.sqrt(a2sq)
v1 = sp.Matrix([1, p_of_a.subs(a, e1)]) * sp.exp(e1 * z)
v2 = sp.Matrix([1, p_of_a.subs(a, e2)]) * sp.exp(e2 * z)
ok("v1 - v2 -> 0 as eta -> 0 (basis degenerate)",
   sp.Matrix([sp.limit(comp, eta, 0) for comp in (v1 - v2)]).norm())
okn("k v2 -> k v1 as eta -> 0: the factor k in eq. 8 only rescales, the pair stays parallel",
    sp.Matrix([sp.limit(comp, eta, 0) for comp in (k * v2 - k * v1)]).subs(z, 0.7).norm())
dq = (v1 - v2) / (e1 - e2)
lim = sp.Matrix([sp.limit(comp, eta, 0) for comp in dq])
okn("lim (v1 - v2)/(a1 - a2) = e^{kz} (z, z - (3-4 sigma)/k)",
    (lim - sp.Matrix([z, z - (3 - 4 * sig) / k]) * sp.exp(k * z)).subs(z, 0.7).norm())
okn("a1 - a2 -> eta sqrt(zeta) = k_g for k >> k_g",
    sp.limit((e1 - e2), k, sp.oo) - eta * s)

# 6. Gravitational wavenumber k_g = eta sqrt(zeta) (eq. 15) in moduli
sig_l = lam / (2 * (lam + mu))
ok("zeta = mu/(lambda + 2 mu)", zeta.subs(sig, sig_l) - mu / (lam + 2 * mu))
kg = (rho * g / mu) * sp.sqrt(zeta.subs(sig, sig_l))
ok("k_g = rho g / sqrt(mu (lambda + 2 mu))", kg - rho * g / sp.sqrt(mu * (lam + 2 * mu)))
ok("incompressible (lambda -> oo): k_g -> 0", sp.limit(kg, lam, sp.oo))
vals = {rho: 3000, g: 9.81, mu: 3e10, lam: 3e10}
print(f"    rho=3000, g=9.81, mu=lambda=3e10 Pa: eta = {float((rho*g/mu).subs(vals)):.3e} 1/m,"
      f" k_g = {float(kg.subs(vals)):.3e} 1/m, 2 pi/k_g = {float((2*sp.pi/kg).subs(vals))/1e3:.0f} km")

# 7. Extra pair in eqs. 18-19 (A^pm e^{pm kz}, W = pm U): NOT a solution of eq. 3 ...
r = (EP.subs({W: sp.exp(k * z), U: sp.exp(k * z)}).doit() / sp.exp(k * z))
print("    eq.3 residual of e^{kz}(U=1, W=1), P-comp:", sp.simplify(r))
#    ... but u = grad h, h = e^{kz} Y, with phi = g u_z solves eqs. 1-2 for ANY G0
G0, rho0 = sp.symbols("G_0 rho_0", positive=True)
h = sp.exp(k * z) * Y
uh = grad(h)
phi = g * uh[2]
eta_s = rho0 * g / mu
L1 = lap(uh) + beta * grad(div(uh)) + eta_s * grad(uh[2]) - eta_s * ez * div(uh) - (rho0 / mu) * grad(phi)
ok("u = grad(e^{kz}Y), phi = g u_z solves eq. 1", sp.simplify(L1 / Y).norm())
ok("  and eq. 2: lap(phi) = -4 pi rho0 G0 div(u)",
   sp.simplify((sum(sp.diff(phi, xi, 2) for xi in X) + 4 * sp.pi * rho0 * G0 * div(uh)) / Y))
ok("  its (U, W) = k e^{kz} (1, 1): the A^+ direction", sp.simplify(inner(uh, B) - k * sp.exp(k * z))
   + sp.simplify(inner(uh, P) - k * sp.exp(k * z)))
