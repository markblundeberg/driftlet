"""The normalised complete Fermi–Dirac integrals, independently of driftlet: 𝓕_j(x) =
−Li_{j+1}(−e^x) (mpmath's polylog, 40 digits), 𝓕_{1/2} and its slope 𝓕_{−1/2}, checked against
mpmath's quadrature of (1/Γ(j+1))∫₀^∞ t^j/(1 + e^{t−x}) dt at each point (the larger of the two
routes' differences is written as `routes`). Its inverse is tested through 𝓕_{1/2} itself.
Run: python3 fermi.py > fermi.ndjson"""
import json
import mpmath as mp
mp.mp.dps = 40
def F(j, x):
    return mp.re(-mp.polylog(j + 1, -mp.exp(x)))
def Fq(j, x):
    f = lambda t: t ** j / (1 + mp.exp(t - x))
    pts = [0, max(x, 0) / 2, max(x, 0), max(x, 0) + 40, mp.inf]
    return mp.quad(f, sorted(set(pts))) / mp.gamma(j + 1)
xs = [-40, -20, -10, -5, -2, -1, -0.5, 0, 0.3, 1, 2, 3.7, 5, 8, 12, 17, 25, 33, 41, 50, 55, 60]
for x in xs:
    x = mp.mpf(x)
    a, b = F(mp.mpf(1) / 2, x), F(-mp.mpf(1) / 2, x)
    qa, qb = Fq(mp.mpf(1) / 2, x), Fq(-mp.mpf(1) / 2, x)
    routes = max(abs(qa / a - 1), abs(qb / b - 1))
    print(json.dumps({'x': float(x), 'F12': mp.nstr(a, 25), 'Fm12': mp.nstr(b, 25), 'routes': float(routes)}))
