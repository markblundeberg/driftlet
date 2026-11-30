"""A degenerate n⁺p silicon diode, solved independently of driftlet: steady drift–diffusion with
Fermi–Dirac statistics for both carriers, as a boundary-value problem in scipy's solve_bvp
(collocation, its own mesh). The model is the same as test2/statistics.test.js's device, written
from the physics, not from driftlet's code:
    ψ' = −D/ε,  D' = F(p − n + N(x))                  (Gauss; N the net doping, mol/m³)
    n = N_c 𝓕_{1/2}((ψ − φ_n)/V_T),  p = N_v 𝓕_{1/2}((φ_p − ψ − E_g)/V_T)
    φ_n' = N_n V_T/(D_n n),  φ_p' = −N_p V_T/(D_p p)   (fluxes in μ̄: the generalised Einstein relation)
    N_n' = N_p' = −R,  R = k n p (1 − e^{−(φ_p − φ_n)/V_T})   (mass action: its prefactor in concentrations,
                                                       its affinity from the levels)
with φ_n = −μ̄_e/F, φ_p = μ̄_h/F; at each contact φ_n = φ_p (0 left, V right) and neutrality. The
current density is F(N_p − N_n). 𝓕_{1/2} is mpmath's polylog, tabulated at 40 digits and
interpolated by a quintic spline in ζ (its error below 1e-11, checked at the midpoints), e^ζ's own
series below ζ = −30. The doping changes over ~2 nm, N(x) = (N_D − N_A)/2 − (N_D + N_A)/2·tanh((x − 0.2 µm)/1 nm),
which the test gives driftlet as a fixed-charge profile. Biases 0.1–0.3 V (above, solve_bvp needs more
than 6e5 nodes); its tolerance 1e-7 (the current agrees with 1e-6's to 7e-12).
Run: python3 diode_fd.py 1e-7 > diode_fd.ndjson"""
import json, sys
import numpy as np
import mpmath as mp
from scipy.integrate import solve_bvp
from scipy.interpolate import make_interp_spline

mp.mp.dps = 40
F = 96485.33212331001; R = 8.31446261815324; T = 300.0; VT = R * T / F; EPS0 = 8.8541878188e-12; NA = 6.02214076e23
eps = 11.9 * EPS0
Eg = 1.1242
NcCm, NvCm = 2.86e19, 3.10e19  # (Green, J. Appl. Phys. 67, 2944, 1990, Table I at 300 K: src2/data.js's silicon)
Nc, Nv = NcCm * 1e6 / NA, NvCm * 1e6 / NA
Dn, Dp = 1500e-4 * VT, 450e-4 * VT
ND, NAc = 5 * Nc, 1e17 * 1e6 / NA
Ln, Lp = 0.2e-6, 1.0e-6
k = 1e7

# 𝓕_{1/2} and its slope on ζ ∈ [−30, 40]
zs = np.linspace(-30, 40, 7001)
Fv = np.array([float(mp.re(-mp.polylog(1.5, -mp.exp(z)))) for z in zs])
spl = make_interp_spline(zs, np.log(Fv), k=5)
dspl = spl.derivative()
mid = zs[:-1] + 0.5 * (zs[1] - zs[0])
print("spline built", file=sys.stderr, flush=True)
check = max(abs(np.exp(spl(z)) / float(mp.re(-mp.polylog(1.5, -mp.exp(z)))) - 1) for z in mid[::97])
def F12(z):
    z = np.asarray(z, dtype=float)
    out = np.empty_like(z); d = np.empty_like(z)
    lo = z < -30
    e = np.exp(z[lo]); out[lo] = e - e * e / 2 ** 1.5 + e ** 3 / 3 ** 1.5; d[lo] = e - e * e / 2 ** 0.5 + e ** 3 / 3 ** 0.5
    hi = ~lo
    lf = spl(z[hi]); out[hi] = np.exp(lf); d[hi] = out[hi] * dspl(z[hi])
    return out, d

Ltot = Ln + Lp
def dop(x):
    return 0.5 * (ND - NAc) - 0.5 * (ND + NAc) * np.tanh((x - Ln) / 1e-9)

def rhs(x, y):
    psi, Dd, pn, pp, Nn, Np = y
    zn = (psi - pn) / VT; zp = (pp - psi - Eg / 1.0 * F / F) / VT
    n, _ = F12(zn); p, _ = F12(zp); n = Nc * n; p = Nv * p
    Rr = k * n * p * (-np.expm1(-(pp - pn) / VT))
    return np.vstack([-Dd / eps, F * (p - n + dop(x)), Nn * VT / (Dn * n), -Np * VT / (Dp * p), -Rr, -Rr])

def neutral_psi(N, phin, phip):
    # ψ with p − n + N = 0 at levels φ_n, φ_p (bisection)
    lo, hi = -2.0, 3.0
    for _ in range(200):
        m = 0.5 * (lo + hi)
        n = Nc * F12(np.array([(m - phin) / VT]))[0][0]; p = Nv * F12(np.array([(phip - m - Eg) / VT]))[0][0]
        if p - n + N > 0: lo = m
        else: hi = m
    return 0.5 * (lo + hi)

# scaled: x in X0 = 10 nm, ψ and φ in V_T, D in F·N_A·X0, fluxes in J0 = 1 mA/m² (/F)
X0, J0 = 1e-8, 1e-3 / F
SC = np.array([[VT], [F * NAc * X0], [VT], [VT], [J0], [J0]])
def rhs_s(xs, y):
    return rhs(xs * X0, y * SC) * X0 / SC

def solve(V, guess, tol):
    psiL, psiR = neutral_psi(dop(0.0), 0.0, 0.0), neutral_psi(dop(Ltot), V, V)
    bc = lambda ya, yb: np.array([ya[2], ya[3], ya[0] - psiL / VT, yb[2] - V / VT, yb[3] - V / VT, yb[0] - psiR / VT])
    return solve_bvp(rhs_s, bc, guess[0], guess[1], tol=tol, max_nodes=600000)

xs = np.unique(np.concatenate([np.linspace(0, Ltot / X0, 300), Ln / X0 + np.linspace(-5, 5, 400)]))
y = np.zeros((6, xs.size))
y[0] = np.where(xs < Ln / X0, neutral_psi(dop(0.0), 0, 0), neutral_psi(dop(Ltot), 0, 0)) / VT
TOL = float(sys.argv[1]) if len(sys.argv) > 1 else 1e-8
for V in [0.0, 0.1, 0.2, 0.3]:
    s = solve(V, (xs, y), 1e-6 if V == 0 else TOL)
    print("V", V, s.success, s.message, s.x.size, file=sys.stderr, flush=True)
    if not s.success:
        print(json.dumps({'V': V, 'error': s.message})); sys.exit(1)
    xs, y = s.x, s.y
    if V > 0:
        J = -F * J0 * (s.y[5] - s.y[4])  # (the current into the right contact, driftlet's sign)
        print(json.dumps({'V': V, 'J': float(np.median(J)), 'Jspread': float(np.ptp(J) / abs(np.median(J))), 'nodes': int(s.x.size), 'tol': TOL, 'splineCheck': float(check), 'NvCm3': NvCm}), flush=True)
