"""Frumkin's (the regular solution's) isotherm, independently of driftlet: θ(ζ) from
ln(θ/(1 − θ)) + gθ = ζ by mpmath's bisection on y = ln(θ/(1 − θ)) at 50 digits (the left side rises
monotonically in y for every g > −4, so its root is unique), with 1 − θ and dθ/dζ =
θ(1 − θ)/(1 + gθ(1 − θ)). The grid covers the 2B faces review's: g from −3.999999 to 200, ζ across
each isotherm's whole rise. Run: python3 frumkin.py > frumkin.ndjson"""
import json
import mpmath as mp
mp.mp.dps = 50
def theta(z, g):
    lo, hi = z - max(g, 0) - 1, z - min(g, 0) + 1
    f = lambda y: y + g / (1 + mp.exp(-y)) - z
    for _ in range(400):
        mid = (lo + hi) / 2
        if f(mid) < 0: lo = mid
        else: hi = mid
    y = (lo + hi) / 2
    t, u = 1 / (1 + mp.exp(-y)), 1 / (1 + mp.exp(y))
    return t, u, t * u / (1 + g * t * u)
for g in ['-3.999999', '-3.99', '-3', '-1', '0.5', '2', '4', '6', '10', '11.475', '12', '15', '20', '50', '200']:
    G = mp.mpf(float(g))
    for k in range(-12, 13):
        z = mp.mpf(float(mp.mpf(k) / 12 * (12 + abs(G)) + max(G, 0) / 2))  # (the double the code is given)
        t, u, d = theta(z, G)
        print(json.dumps({'g': float(G), 'zeta': float(z), 'theta': mp.nstr(t, 25), 'bare': mp.nstr(u, 25), 'slope': mp.nstr(d, 25)}))
