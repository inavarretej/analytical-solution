# /// script
# dependencies = ["sympy", "mpmath"]
# ///
"""Extra checks for the RSS of the Foulger diffusion model: Elsasser origin of the
diffusion equation, similarity solution, Laplace and Fourier transforms of the STEP,
wavenumber-integral form of the RSS, near-axis strain rate, single-pulse peak time.
Run with:  uv run --script src/checks/foulger_rss_extra.py
"""
import sympy as sp, mpmath as mp
mp.mp.dps = 25
ok = lambda n, e: print(f"[{'PASS' if sp.simplify(e) == 0 else 'FAIL'}] {n}")
x, t, k, kap, b, s, H, h, eta, Ep = sp.symbols("x t k kappa b s H h_a eta Ep", positive=True)
# Elsasser: H dsigma/dx = eta u_t/h_a, sigma = Ep u_x  ->  u_t = (Ep H h_a/eta) u_xx
u = sp.Function("u")(x, t)
ok("Elsasser balance gives kappa = Ep H h_a / eta", sp.solve(sp.Eq(H*Ep*sp.diff(u,x,2), eta*sp.diff(u,t)/h), sp.diff(u,t))[0] - Ep*H*h/eta*sp.diff(u,x,2))
# similarity solution
z = sp.symbols("z", positive=True); f = sp.Function("f")
ode = sp.diff(f(z), z, 2) + 2*z*sp.diff(f(z), z)
print("  similarity ODE solution:", sp.dsolve(ode))
U = b/2*sp.erfc(z)
ok("f = (b/2) erfc(z) solves f'' + 2 z f' = 0", sp.diff(U,z,2) + 2*z*sp.diff(U,z))
# Laplace-domain BVP: s ubar = kappa ubar'' ; ubar(0) = b/(2s)
ub = b/(2*s)*sp.exp(-x*sp.sqrt(s/kap))
ok("ubar = b/(2s) e^{-x sqrt(s/kappa)} solves s ubar = kappa ubar''", s*ub - kap*sp.diff(ub, x, 2))
Lnum = mp.quad(lambda tt: mp.mpf(1.3)/2*mp.erfc(mp.mpf(2)/(2*mp.sqrt(mp.mpf(0.7)*tt)))*mp.exp(-mp.mpf(0.9)*tt), [0, 1, 10, mp.inf])
Lex = mp.mpf(1.3)/(2*mp.mpf(0.9))*mp.exp(-2*mp.sqrt(mp.mpf(0.9)/mp.mpf(0.7)))
print(f"[{'PASS' if abs(Lnum-Lex) < 1e-15 else 'FAIL'}] L[(b/2) erfc(x/2sqrt(kappa t))] = ubar (numeric, b=1.3,x=2,kappa=0.7,s=0.9: {float(Lnum):.12f} vs {float(Lex):.12f})")
# Fourier in x: d/dx erf(x/2sqrt(kt)) = e^{-x^2/4kt}/sqrt(pi k t); its FT = 2 e^{-k^2 kappa t}
X = sp.symbols("X", real=True)
ft = sp.integrate(sp.exp(-X**2/(4*kap*t))/sp.sqrt(sp.pi*kap*t)*sp.cos(k*X), (X, -sp.oo, sp.oo))
ok("FT[d/dx erf] = 2 e^{-kappa k^2 t}", sp.simplify(ft - 2*sp.exp(-kap*k**2*t)))
T, tau = sp.symbols("T tau", positive=True)
n = sp.symbols("n", integer=True, nonnegative=True)
lam = sp.symbols("lambda", positive=True); rr = sp.symbols("r", positive=True)
ok("sum_n lam e^{-lam(tau+nT)} = lam e^{-lam tau}/(1-e^{-lam T})",
   sp.simplify(lam*sp.exp(-lam*tau)*sp.summation(rr**n, (n, 0, sp.oo)).args[0][0].subs(rr, sp.exp(-lam*T)) - lam*sp.exp(-lam*tau)/(1-sp.exp(-lam*T))))
ok("g(lam) -> 1/T as lam -> 0", sp.limit(lam*sp.exp(-lam*tau)/(1-sp.exp(-lam*T)), lam, 0) - 1/T)
# numerics: k-integral form vs Fourier-series form
mp.mp.dps = 25
yr = mp.mpf(365*24*3600); kN, bN = mp.mpf("2.70"), mp.mpf("2.81"); TN = bN/(mp.mpf("0.018")/yr)
def v_k(Xm, ta):
    g = lambda kk: kN*kk**2*mp.exp(-kN*kk**2*ta)/(-mp.expm1(-kN*kk**2*TN))
    return bN/mp.pi*mp.quadosc(lambda kk: g(kk)*mp.sin(kk*Xm)/kk, [0, mp.inf], omega=Xm)
def v_ser(Xm, ta):
    M = int((45/Xm)**2*kN*TN/mp.pi) + 50
    return bN/(2*TN)*(1 + 2*mp.fsum(mp.exp(-mp.sqrt(mp.pi*m/(kN*TN))*Xm)*mp.cos(2*mp.pi*m*ta/TN - mp.sqrt(mp.pi*m/(kN*TN))*Xm) for m in range(1, M+1)))
w = 0
for Xkm in (10, 40, 120):
    for fr in (0.05, 0.5):
        a1, a2 = v_k(Xkm*1000, fr*TN), v_ser(mp.mpf(Xkm*1000), fr*TN)
        w = max(w, abs(a1-a2)/abs(a2))
print(f"[{'PASS' if w < 1e-8 else 'FAIL'}] k-integral form = time-Fourier series (max rel diff {float(w):.1e})")
# tau-mean of v_R over a cycle is V/2 = b/(2T) at every x (only m = 0 survives): trivial; check phase speed
print("  phase speed of harmonic m: c_m = w_m/q_m = sqrt(2 kappa w_m)")
for m in (1, 2, 5):
    wm = 2*mp.pi*m/TN; qm = mp.sqrt(wm/(2*kN))
    print(f"   m={m}: skin depth {float(1/qm)/1e3:6.1f} km, wavelength {float(2*mp.pi/qm)/1e3:6.0f} km, phase speed {float(wm/qm*yr)/1e3:6.2f} km/yr")

# near-axis limit: v_R ~ x * b/(4 sqrt(pi kappa)) T^{-3/2} zeta(3/2, tau/T); peak time of a single pulse t* = x^2/(6 kappa)
def v_dir(Xm, ta, N0=200):
    vF = lambda tt: bN*Xm/(4*mp.sqrt(mp.pi*kN))*tt**-1.5*mp.exp(-Xm**2/(4*kN*tt))
    c = Xm**2/(4*kN)
    tail = mp.nsum(lambda j: (-c)**j/mp.factorial(j)*TN**(-(mp.mpf(3)/2+j))*mp.zeta(mp.mpf(3)/2+j, N0+ta/TN), [0, mp.inf])
    return mp.fsum(vF(ta+n*TN) for n in range(N0)) + bN*Xm/(4*mp.sqrt(mp.pi*kN))*tail
for fr in (0.1, 0.5):
    Xm = mp.mpf(50)
    lim = bN/(4*mp.sqrt(mp.pi*kN))*TN**-1.5*mp.zeta(1.5, fr)
    rel = abs(v_dir(Xm, fr*TN)/Xm - lim)/lim
    print(f"[{'PASS' if rel < 1e-6 else 'FAIL'}] axis strain rate tau={fr}T: {float(lim*yr):.3e} /yr (rel diff {float(rel):.1e})")
tt = sp.symbols("tt", positive=True); cc = sp.symbols("c", positive=True)
ok("single-pulse velocity peaks at t* = 2c/3 = x^2/(6 kappa)", sp.solve(sp.diff(tt**sp.Rational(-3,2)*sp.exp(-cc/tt), tt), tt)[0] - 2*cc/3)
