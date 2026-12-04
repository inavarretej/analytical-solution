# /// script
# dependencies = ["mpmath"]
# ///
"""EV STEP interior velocity: closed form with Z = z + a t against the theta integrals of src/halfspace.jl.
Run with:  uv run --script src/checks/ev_interior_closed_form_check.py
"""
import mpmath as mp
mp.mp.dps = 20
b, a, t = mp.mpf("0.662"), mp.mpf("4.103e-5"), 0.25 * 10.306 * 365.25 * 86400
V = lambda x: b * a / mp.pi * x / (x**2 + (a * t)**2)
def num(x, z):
    # theta integrals of src/halfspace.jl, split at the axis crossing
    th0 = mp.atan(x / z); pts = sorted(set([-mp.pi/2, th0, mp.pi/2]))
    vx = mp.quad(lambda th: 2/mp.pi * mp.sin(th)**2 * V(x - z*mp.tan(th)), pts)
    vz = mp.quad(lambda th: 2/mp.pi * mp.sin(th)*mp.cos(th) * V(x - z*mp.tan(th)), pts)
    return vx, vz
def closed(x, z):
    Z = z + a * t; D = x**2 + Z**2
    return b*a/mp.pi * (x/D - 2*x*z*Z/D**2), -b*a/mp.pi * z*(Z**2 - x**2)/D**2
for x, z in ((2e4, 5e4), (3e3, 2e3), (-2e4, 5e4), (2e5, 1.26e3), (100., 42.)):
    n, c = num(mp.mpf(x), mp.mpf(z)), closed(mp.mpf(x), mp.mpf(z))
    print(f"({x:9.0f},{z:8.0f}) vx {float(n[0]):+.6e} {float(c[0]):+.6e}  rel {float(abs(n[0]/c[0]-1)):.1e} | vz {float(n[1]):+.6e} {float(c[1]):+.6e}  rel {float(abs(n[1]/c[1]-1)):.1e}")
