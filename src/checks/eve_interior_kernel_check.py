# /// script
# dependencies = ["sympy"]
# ///
"""Is the surface-to-interior velocity kernel of the EV half-space valid for a Maxwell half-space?

Plane strain, one wavenumber k > 0, depth z > 0, surface z = 0 with v_x = V(t) sin(kx), v_z = 0.
Candidate kernel: v_x = V (1 - kz) e^{-kz} sin(kx),  v_z = -V kz e^{-kz} cos(kx).

Part 1: INCOMPRESSIBLE Maxwell half-space, deviatoric law s' + s/tau_R = 2 mu e_dot, in the time domain,
        for an arbitrary surface history V(t) and an arbitrary initial stress amplitude S0.
Part 2: the same stress with the plate gives alpha(k) = a k/(1 + tau_R a k).
Part 3: COMPRESSIBLE elastic half-space (the instantaneous limit of a compressible Maxwell medium).
Run with:  uv run --script src/checks/eve_interior_kernel_check.py
"""
import sympy as sp

def ok(name, e):
    print(f"[{'PASS' if sp.simplify(e) == 0 else 'FAIL'}] {name}")

x, z, t, tp = sp.symbols("x z t t'", real=True)
k, mu, tauR, S0, D = sp.symbols("k mu tau_R S_0 D", positive=True)
V = sp.Function("V")
S = sp.Function("S")       # stress amplitude, S' + S/tau_R = V

# ── Part 1. Incompressible Maxwell ───────────────────────────────────────────
Vt = V(t)
vx = Vt * (1 - k * z) * sp.exp(-k * z) * sp.sin(k * x)
vz = -Vt * k * z * sp.exp(-k * z) * sp.cos(k * x)
ok("incompressible: div v = 0", sp.diff(vx, x) + sp.diff(vz, z))
ok("surface: v_x(z=0) = V sin kx", vx.subs(z, 0) - Vt * sp.sin(k * x))
ok("surface: v_z(z=0) = 0", vz.subs(z, 0))

# Strain rates with unit V, so that the Maxwell law separates: e_dot_ij(x,z,t) = V(t) E_ij(x,z)
vx1, vz1 = vx / Vt, vz / Vt
Exx, Ezz = sp.diff(vx1, x), sp.diff(vz1, z)
Exz = (sp.diff(vx1, z) + sp.diff(vz1, x)) / 2
# Stress: s_ij(x,z,t) = 2 mu S(t) E_ij, with S' + S/tau_R = V and S(0+) = S0 free. Check the Maxwell ODE:
St = S(t)
sxx, szz, sxz = 2 * mu * St * Exx, 2 * mu * St * Ezz, 2 * mu * St * Exz
ode = sp.Eq(sp.diff(St, t), Vt - St / tauR)
ok("Maxwell law: d(s_xz)/dt + s_xz/tau_R = 2 mu e_dot_xz, when S' + S/tau_R = V",
   (sp.diff(sxz, t).subs(sp.diff(St, t), ode.rhs) + sxz / tauR - 2 * mu * Vt * Exz))
ok("Maxwell law: d(s_xx)/dt + s_xx/tau_R = 2 mu e_dot_xx",
   (sp.diff(sxx, t).subs(sp.diff(St, t), ode.rhs) + sxx / tauR - 2 * mu * Vt * Exx))
# Equilibrium for every t: a pressure with the same time factor S(t) closes it
p = 2 * mu * St * (2 * k * sp.exp(-k * z) * sp.cos(k * x)) * sp.Symbol("c_p")
cp = sp.Symbol("c_p")
fx = sp.diff(sxx, x) + sp.diff(sxz, z) - sp.diff(p, x)
fz = sp.diff(sxz, x) + sp.diff(szz, z) - sp.diff(p, z)
sol = sp.solve(sp.simplify(fx / (2 * mu * St * sp.exp(-k * z) * sp.sin(k * x))), cp)
print(f"  pressure amplitude c_p = {sol}")
ok("equilibrium x, every t, any S(t), with that pressure", fx.subs(cp, sol[0]))
ok("equilibrium z, every t, any S(t), with that pressure", fz.subs(cp, sol[0]))

# ── Part 2. Traction on the plate and alpha(k) ───────────────────────────────
# Traction felt by the plate from the half-space (z increases downwards): +s_xz at z = 0, in the x equation.
trac = sp.simplify(sxz.subs(z, 0) / (St * sp.sin(k * x)))
print(f"  s_xz(z=0) = ({trac}) S(t) sin kx")
ok("s_xz(z=0) = -2 mu k S(t) sin kx, the elastic form of the viscous traction -2 eta k V", trac + 2 * mu * k)
# Plate: D u_xx + s_xz(z=0) = 0 for t > 0, u = U(t) sin kx, U' = V  ->  -D k^2 U - 2 mu k S = 0, so S = -l k U, l = D/(2 mu)
# With S' + S/tau_R = V and U' = V:  -l k V - l k U/tau_R = V  ->  V = -U (l k/tau_R)/(1 + l k)
U, ell = sp.symbols("U ell", positive=True)
a = ell / tauR
Sv, Vv = -ell * k * U, sp.Symbol("Vv")
sv = sp.solve(sp.Eq(-ell * k * Vv + Sv / tauR, Vv), Vv)[0]
ok("plate + Maxwell traction: V = -alpha U, alpha = a k/(1 + tau_R a k), a = l/tau_R", sv + U * a * k / (1 + tauR * a * k))
nu, E, H, eta = sp.symbols("nu E H eta", positive=True)
ok("l = D/(2 mu) with mu = E/(2(1+nu)), D = E H/(1-nu^2): l = H/(1-nu)",
   (E * H / (1 - nu**2)) / (2 * E / (2 * (1 + nu))) - H / (1 - nu))

# ── Part 3. Compressible elastic half-space, same boundary data ──────────────
# Navier with ratio N = (1 - 2 nu)^{-1}: lap(u) + N grad(div u) = 0. Ansatz u_x = (1 + A k z) e^{-kz} sin kx, u_z = B k z e^{-kz} cos kx
A, B = sp.symbols("A B")
ux = (1 + A * k * z) * sp.exp(-k * z) * sp.sin(k * x)
uz = B * k * z * sp.exp(-k * z) * sp.cos(k * x)
dv = sp.diff(ux, x) + sp.diff(uz, z)
N = 1 / (1 - 2 * nu)
eq1 = sp.diff(ux, x, 2) + sp.diff(ux, z, 2) + N * sp.diff(dv, x)
eq2 = sp.diff(uz, x, 2) + sp.diff(uz, z, 2) + N * sp.diff(dv, z)
c1 = sp.simplify(eq1 / (sp.exp(-k * z) * sp.sin(k * x)))
c2 = sp.simplify(eq2 / (sp.exp(-k * z) * sp.cos(k * x)))
s_ab = sp.solve([sp.numer(sp.together(c1)).subs(z, 0), sp.numer(sp.together(c2)).subs(z, 0)], [A, B], dict=True)[0]
print(f"  compressible: A = {sp.simplify(s_ab[A])}, B = {sp.simplify(s_ab[B])}")
ok("compressible: Navier x satisfied at every z", c1.subs(s_ab))
ok("compressible: Navier z satisfied at every z", c2.subs(s_ab))
ok("compressible: A = -1/(3 - 4 nu)", s_ab[A] + 1 / (3 - 4 * nu))
ok("compressible: B = -1/(3 - 4 nu)", s_ab[B] + 1 / (3 - 4 * nu))
exz_c = (sp.diff(ux.subs(s_ab), z) + sp.diff(uz.subs(s_ab), x))
tr_c = sp.simplify(mu * exz_c.subs(z, 0) / sp.sin(k * x))
print(f"  compressible surface shear stress = ({sp.simplify(tr_c)}) U sin kx")
ok("compressible: traction = -2 mu k * 2(1-nu)/(3-4 nu) U", tr_c + 2 * mu * k * 2 * (1 - nu) / (3 - 4 * nu))
ok("nu = 1/2 recovers kernel (1 - kz) and traction -2 mu k", (A.subs(s_ab) + 1).subs(nu, sp.Rational(1, 2)) + (tr_c + 2 * mu * k).subs(nu, sp.Rational(1, 2)))
print(f"  nu = 1/4: A = {s_ab[A].subs(nu, sp.Rational(1, 4))}, traction factor 2(1-nu)/(3-4nu) = {(2 * (1 - nu) / (3 - 4 * nu)).subs(nu, sp.Rational(1, 4))}")

# ── Part 4. Where the theta convolution comes from ───────────────────────────
# Stream function psi = f(z) sin kx, v_x = psi_z, v_z = -psi_x, biharmonic; decay and v_z(0) = 0 leave f = V z e^{-kz}.
X = sp.Symbol("X", real=True)
Z, K_, Th = sp.symbols("Z K_ theta", positive=True)
f = z * sp.exp(-k * z)
ok("(d2/dz2 - k^2)^2 f = 0 for f = z e^{-kz}", sp.diff(f, z, 4) - 2 * k**2 * sp.diff(f, z, 2) + k**4 * f)
ok("v_x = f'(z) sin kx is kernel (1 - kz) e^{-kz}", sp.diff(f, z) - (1 - k * z) * sp.exp(-k * z))
ok("v_z = -k f(z) cos kx is kernel -kz e^{-kz}", -k * f + k * z * sp.exp(-k * z))
# Inverse transforms of the two kernels, as Green's functions in the distance xi = x - x'
I_c0 = Z / (Z**2 + X**2)                                # int_0^inf e^{-kZ} cos(kX) dk
I_c1 = (Z**2 - X**2) / (Z**2 + X**2)**2                 # int_0^inf k e^{-kZ} cos(kX) dk
I_s1 = 2 * Z * X / (Z**2 + X**2)**2                     # int_0^inf k e^{-kZ} sin(kX) dk
ok("int k e^{-kZ} cos kX = -d/dZ of int e^{-kZ} cos kX", -sp.diff(I_c0, Z) - I_c1)
ok("int k e^{-kZ} sin kX = -d/dX of int k^0 ... (= -d/dZ of X/(Z^2+X^2))", -sp.diff(X / (Z**2 + X**2), Z) - I_s1)
Gx = (I_c0 - Z * I_c1) / sp.pi
Gz = Z * I_s1 / sp.pi
ok("G_x = (2/pi) Z X^2/(X^2+Z^2)^2", Gx - 2 / sp.pi * Z * X**2 / (X**2 + Z**2)**2)
ok("G_z = (2/pi) Z^2 X/(X^2+Z^2)^2", Gz - 2 / sp.pi * Z**2 * X / (X**2 + Z**2)**2)
# Change of variable x' = x - Z tan(theta): X = Z tan(theta), dx' -> Z sec^2(theta) d(theta)
th = sp.Symbol("theta", real=True)
ok("G_x dx' = (2/pi) sin^2(theta) d(theta)", sp.simplify((Gx.subs(X, Z * sp.tan(th)) * Z / sp.cos(th)**2 - 2 / sp.pi * sp.sin(th)**2).rewrite(sp.cos)))
ok("G_z dx' = (2/pi) sin(theta) cos(theta) d(theta)", sp.simplify((Gz.subs(X, Z * sp.tan(th)) * Z / sp.cos(th)**2 - 2 / sp.pi * sp.sin(th) * sp.cos(th)).rewrite(sp.cos)))
