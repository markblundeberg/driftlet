"""A three-ion liquid junction with eddy mixing, solved independently of driftlet (the expert reading's
junction3.py, ~/.cache/driftlet-claude/2.0/expert-read/scripts, with driftlet's constants): HCl 90 +
KCl 10 | HCl 5 + KCl 50 mol/m³ over 100 µm at 25 °C, steady, electroneutral, at zero current,
    N = −(diag(D c) + D_mix P)∇η,  P = C − (Cz)(Cz)ᵀ/(zᵀCz),  η = ln c + zφ̂ (thermal units),
by shooting on (N_H, N_K) (scipy LSODA, rtol 1e-11; fsolve to 1e-13). Its diffusion potential φ(L) − φ(0)
at D_mix 0 (Planck's junction), 1e-8 and 1e-6 m²/s, and Henderson's closed form (linear mixing of the
two solutions), which mixing approaches: a binary salt's EMF is unchanged by mixing, a mixture's isn't.
Run: python3 junction3.py > junction3.ndjson"""
import json
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import fsolve
z = np.array([1.0, 1.0, -1.0]); D = np.array([9.31e-9, 1.96e-9, 2.03e-9]); L = 1e-4
left = np.array([90.0, 10.0]); right = np.array([5.0, 50.0])
def rhs(x, y, N2, Dm):
    cH, cK, phi = y; c = np.array([cH, cK, cH + cK])
    N = np.array([N2[0], N2[1], N2[0] + N2[1]])
    Cz = c * z; P = np.diag(c) - np.outer(Cz, Cz) / (z @ Cz)
    M = np.diag(D * c) + Dm * P
    g = -np.linalg.solve(M, N)
    dphi = (c[0]*g[0] + c[1]*g[1] - c[2]*g[2]) / (c.sum())
    return [cH * (g[0] - dphi), cK * (g[1] - dphi), dphi]
def shoot(N2, Dm):
    s = solve_ivp(rhs, [0, L], [*left, 0.0], args=(N2, Dm), rtol=1e-11, atol=1e-14, method='LSODA')
    return s.y[:, -1]
def solve(Dm):
    sc = 1e-9 * 50 / L
    f = lambda n: (shoot(n * sc, Dm)[:2] - right) / 50
    n = fsolve(f, [0.5, -0.5], xtol=1e-13)
    end = shoot(n * sc, Dm)
    return end[2], np.max(np.abs(end[:2] - right))
VT = 8.31446261815324 * 298.15 / 96485.33212331001
for Dm in [0, 1e-8, 1e-6]:
    dphi, miss = solve(Dm)
    print(json.dumps({'Dmix': Dm, 'dphi': float(dphi * VT), 'miss': float(miss)}))
cl = np.array([*left, left.sum()]); cr = np.array([*right, right.sum()])
num = np.sum(z * D * (cr - cl)); den = np.sum(z**2 * D * (cr - cl))
dl = np.sum(z**2 * D * cl); dr = np.sum(z**2 * D * cr)
print(json.dumps({'henderson': float(-num / den * np.log(dr / dl) * VT)}))
