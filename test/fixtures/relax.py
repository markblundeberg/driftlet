"""The adsorbate's relaxation at a held potential, independently: with θ prescribed (not in
equilibrium) the triple layer's electrostatics solved as in triple.py (the solution side at its
bath's levels: its bulk and layers fast against the exchange), the affinity a = η_sol − η_ads and
the exchange r = k·(c_OHP/c_ref)·(1 − θ)·(1 − e^{−a}). Linear relaxation of Γ = Γ_s·θ:
λ = −(dr/dθ)/Γ_s at equilibrium, by a central difference at 40 digits (h = 1e-15)."""
import json, sys
import mpmath as mp
mp.mp.dps = 40
F = mp.mpf('96485.33212331001'); R = mp.mpf('8.31446261815324'); EPS0 = mp.mpf('8.8541878188e-12')
def relax(ions, ads, V, C=0.2, Cio=0.8, T=298.15, epsr=78.3, cref=1000):
    T = mp.mpf(T); RT = R * T; VT = RT / F; eps = mp.mpf(epsr) * EPS0; C = mp.mpf(C); Cio = mp.mpf(Cio); V = mp.mpf(V)
    ions = [(n, z, mp.mpf(c)) for n, z, c in ions]
    def q(s):
        S = sum(c * (mp.exp(-z * s) - 1) for _, z, c in ions)
        return -mp.sign(s) * mp.sqrt(2 * eps * RT * S) if s != 0 else mp.mpf(0)
    name, mu0, sites, g, k = ads['species'], mp.mpf(ads['mu0']), mp.mpf(ads['sites']), mp.mpf(ads['g']), mp.mpf(ads['k'])
    z = [zz for n, zz, c in ions if n == name][0]; c = [cc for n, zz, cc in ions if n == name][0]
    start = [V * 0.3, V * 0.7, V * 0.75]
    def planes(th):
        def eqs(pOL, pIR, pOR):
            Dm = C * (pOL - pIR); Dio = Cio * (pIR - pOR); qa = z * F * sites * th
            return [q(pOL / VT) - Dm, Dio - Dm - qa, q((pOR - V) / VT) + Dio]
        x = mp.findroot(eqs, tuple(start), tol=mp.mpf('1e-35'), maxsteps=200)
        start[:] = list(x)
        return x
    def affinity(th):
        pOL, pIR, pOR = planes(th)
        return (mp.log(c / cref) + z * V / VT) - (mu0 / RT + mp.log(th / (1 - th)) + g * th + z * pIR / VT)
    # equilibrium: the four equations of triple.py together
    def eq4(pOL, pIR, pOR, y):
        th = 1 / (1 + mp.exp(-y)); Dm = C * (pOL - pIR); Dio = Cio * (pIR - pOR); qa = z * F * sites * th
        return [q(pOL / VT) - Dm, Dio - Dm - qa, q((pOR - V) / VT) + Dio, y + g * th - (mp.log(c / cref) - mu0 / RT + z * (V - pIR) / VT)]
    pOL, pIR, pOR, y = mp.findroot(eq4, (V * 0.3, V * 0.7, V * 0.75, mp.mpf(-3)), tol=mp.mpf('1e-35'), maxsteps=200)
    th = 1 / (1 + mp.exp(-y)); start[:] = [pOL, pIR, pOR]
    cO = c * mp.exp(-z * (pOR - V) / VT)
    h = mp.mpf('1e-15')
    dadth = (affinity(th + h) - affinity(th - h)) / (2 * h)
    lam = -k * (cO / cref) * (1 - th) * dadth / sites
    return {'V': float(V), 'ions': [[n, zz, float(cc)] for n, zz, cc in ions], 'ads': ads, 'theta': float(th), 'lambda': float(lam), 'cOHP': float(cO)}
for cs in json.loads(sys.argv[1]): print(json.dumps(relax(**cs)))
