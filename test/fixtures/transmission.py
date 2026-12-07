"""A porous electrode's pore, linearised and solved independently of driftlet: the homogenised
model at ε = 0 (porous-electrode theory), per unit cross-section, at angular frequency ω:
    jω·δc_i = −∂x δJ_i + ν_i·a·δr,     δJ_i = −D_i·(∂x δc_i + z_i c_i ∂x δφ̂),
    neutrality  F·Σ z_i δc_i + a·C·(δV − δφ) = 0  (ρ + aσ = 0, σ = C(V − zeroCharge − φ)),
    δr = r0·δA,  r0 = k0·Π(c/c_ref)^{exponent},  δA = −Σ ν_i (δc_i/c_i + z_i δφ̂) − ν_e·z_e·δV̂
(Butler–Volmer at its equilibrium, the carrier at the port's level), the pore blocked at x = 0
(δJ_i = 0) and open to a bath at x = L (δη_i = δc_i/c_i + z_i δφ̂ = 0). δφ is eliminated by
neutrality, so δc' = −M⁻¹δJ with M = D·(I + (F²/(RT·aC))·c z zᵀ) (rows scaled by z_i c_i), and
[δc, δJ]' is linear with constant coefficients: the particular solution (constant) plus mpmath's
expm, at digits enough for its fastest mode's e^{|λ|L}. The port's current is the charge leaving at the mouth, F·Σ z_i δJ_i(L); Z = δV/I.
Run: python3 transmission.py "$(cat transmission-cases.json)" > transmission.ndjson"""
import json, sys
import mpmath as mp
mp.mp.dps = 40
F = mp.mpf('96485.33212331001'); Rg = mp.mpf('8.31446261815324')
def Z(omega, ions, L, a, C, T=298.15, reaction=None):
    mp.mp.dps = 40
    RT = Rg * mp.mpf(T); VT = RT / F; L = mp.mpf(L); a = mp.mpf(a); C = mp.mpf(C); w = mp.mpf(omega)
    n = len(ions); z = [mp.mpf(i['z']) for i in ions]; c = [mp.mpf(i['c']) for i in ions]; D = [mp.mpf(i['D']) for i in ions]
    aC = a * C
    # δφ = δV + (F/aC)·Σ z δc  (V units); δφ̂ = δφ/VT
    # δJ = −M δc', M_ij = D_i (δ_ij + z_i c_i (F/RT)·(F/aC)·z_j)
    M = mp.matrix(n, n)
    for i in range(n):
        for j in range(n):
            M[i, j] = D[i] * ((1 if i == j else 0) + z[i] * c[i] * F * F / (RT * aC) * z[j])
    Minv = M ** -1
    # sources: s_i = ν_i·a·r0·δA, δA = Σ_k G_k δc_k + g_V δV
    nu = [mp.mpf(0)] * n; G = [mp.mpf(0)] * n; gV = mp.mpf(0); r0 = mp.mpf(0)
    if reaction:
        r0 = mp.mpf(reaction['k0'])
        for i in range(n):
            nu[i] = mp.mpf(reaction['nu'].get(ions[i]['name'], 0))
            if nu[i] < 0: r0 *= (c[i] / 1000) ** (-nu[i] * (1 - mp.mpf(reaction['alpha'])))
            if nu[i] > 0: r0 *= (c[i] / 1000) ** (nu[i] * mp.mpf(reaction['alpha']))
        # δA = −Σν_i(δc_i/c_i + z_i δφ̂) − ν_e z_e δV̂, δφ̂ = (δV + (F/aC)Σ z δc)/VT
        sz = sum(nu[i] * z[i] for i in range(n))
        for k in range(n): G[k] = -nu[k] / c[k] - sz * (F / aC) * z[k] / VT
        nue, ze = mp.mpf(reaction['nu_e']), mp.mpf(-1)
        gV = -sz / VT - nue * ze / VT
    # state y = [δc (n), δJ (n)]: δc' = −Minv δJ; δJ' = −jω δc + ν a r0 (G·δc + gV δV)
    A = mp.matrix(2 * n, 2 * n); f = mp.matrix(2 * n, 1)
    for i in range(n):
        for j in range(n):
            A[i, n + j] = -Minv[i, j]
            A[n + i, j] = (-1j * w if i == j else 0) + nu[i] * a * r0 * G[j]
        f[n + i] = nu[i] * a * r0 * gV   # times δV = 1
    # particular (constant, δJ = 0): A[n:, :n]·δc_p + f[n:] = 0
    B = mp.matrix(n, n)
    for i in range(n):
        for j in range(n): B[i, j] = A[n + i, j]
    cp = -(B ** -1) * mp.matrix([f[n + i] for i in range(n)])
    yp = mp.matrix([cp[i] for i in range(n)] + [0] * n)
    # (e^{AL} holds modes growing and decaying as e^{±|Re λ|L}: the digits to keep the decaying ones)
    with mp.workdps(20):
        grow = max(abs(mp.re(e)) for e in mp.eig(A * L, left=False, right=False))
    mp.mp.dps = 40 + int(2 * float(grow) / 2.302585) + 10
    E = mp.expm(A * L)
    # y(x) = yp + e^{Ax} y0h; at 0: δJ = 0 → y0h[n:] = 0, unknown y0h[:n] = u
    # at L: δη_i = δc_i/c_i + z_i δφ̂ = 0, δφ̂ = (1 + (F/aC) Σ z δc)/VT
    rows = mp.matrix(n, n); rhs = mp.matrix(n, 1)
    def eta_row(vec_c, const):
        return [vec_c[i] / c[i] + z[i] * ((const + (F / aC) * sum(z[k] * vec_c[k] for k in range(n))) / VT) for i in range(n)]
    base = eta_row([yp[i] for i in range(n)], 1)
    for j in range(n):
        col = [E[i, j] for i in range(n)]
        r = eta_row(col, 0)
        for i in range(n): rows[i, j] = r[i]
    for i in range(n): rhs[i] = -base[i]
    u = rows ** -1 * rhs
    y0 = mp.matrix([u[i] for i in range(n)] + [0] * n)
    yL = yp + E * y0
    I = F * sum(z[i] * yL[n + i] for i in range(n))
    Zc = 1 / I
    return [float(mp.re(Zc)), float(mp.im(Zc))]
for cs in json.loads(sys.argv[1]):
    out = {**cs, 'Z': [Z(w, cs['ions'], cs['L'], cs['area'], cs['C'], reaction=cs.get('reaction')) for w in cs['omegas']]}
    print(json.dumps(out))
