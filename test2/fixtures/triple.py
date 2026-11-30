"""The blocking cell with an inner plane on its right side (a triple layer), solved independently
of driftlet at a held potential: bath | salt (ε = 0) | diffuse layer | outer plane L | membrane C |
inner plane R (its adsorbate) | C_io | outer plane R | diffuse layer | salt | bath. Equilibrium:
each side's bulk at its bath's φ (0, V), each layer's charge by the multi-ion first integral
q(s) = −sign(s)·sqrt(2εRT Σ c(e^{−zs} − 1)), the adsorbate in equilibrium with its species at the
bath, ln(θ/(1−θ)) + gθ = ln(c/c_ref) + (μ°_sol − μ°_ads)/RT + z(φ_bath − φ_IHP)/V_T, and Gauss at
each plane. Unknowns φ_OL, φ_IR, φ_OR, θ; mpmath findroot at 40 digits. JSON per case."""
import json, sys
import mpmath as mp
mp.mp.dps = 40
F = mp.mpf('96485.33212331001'); R = mp.mpf('8.31446261815324'); EPS0 = mp.mpf('8.8541878188e-12')
def solve(ions, ads, V, C=0.2, Cio=0.8, T=298.15, epsr=78.3, cref=1000):
    T = mp.mpf(T); RT = R * T; VT = RT / F; eps = mp.mpf(epsr) * EPS0; C = mp.mpf(C); Cio = mp.mpf(Cio); V = mp.mpf(V)
    ions = [(n, z, mp.mpf(c)) for n, z, c in ions]
    def q(s):
        S = sum(c * (mp.exp(-z * s) - 1) for _, z, c in ions)
        return -mp.sign(s) * mp.sqrt(2 * eps * RT * S) if s != 0 else mp.mpf(0)
    name, mu0, sites, g = ads['species'], mp.mpf(ads['mu0']), mp.mpf(ads['sites']), mp.mpf(ads['g'])
    z = [zz for n, zz, c in ions if n == name][0]; c = [cc for n, zz, cc in ions if n == name][0]
    def eqs(pOL, pIR, pOR, y):
        th = 1 / (1 + mp.exp(-y))
        Dm = C * (pOL - pIR); Dio = Cio * (pIR - pOR); qa = z * F * sites * th
        sL, sR = pOL / VT, (pOR - V) / VT
        return [q(sL) - Dm, Dio - Dm - qa, q(sR) + Dio, y + g * th - (mp.log(c / cref) - mu0 / RT + z * (V - pIR) / VT)]
    # a start: no adsorption, the membrane taking most of V
    x = mp.findroot(eqs, (V * 0.3, V * 0.7, V * 0.75, mp.mpf(-3)), tol=mp.mpf('1e-35'), maxsteps=200)
    pOL, pIR, pOR, y = x
    th = 1 / (1 + mp.exp(-y))
    Dm = C * (pOL - pIR); qa = z * F * sites * th; qR = -Cio * (pIR - pOR)
    return {'V': float(V), 'ions': [[n, zz, float(cc)] for n, zz, cc in ions], 'ads': ads, 'phiOL': float(pOL), 'phiIR': float(pIR), 'phiOR': float(pOR), 'theta': float(th), 'sigmaM': float(Dm), 'qa': float(qa), 'qR': float(qR)}
cases = json.loads(sys.argv[1])
for cs in cases: print(json.dumps(solve(**cs)))
