"""Recombination in concentrations under Fermi–Dirac statistics, independently of driftlet: at a
node whose carriers sit at reduced potentials ζ_n, ζ_p (ζ = η − zφ̂ − μ°/RT), the concentrations by
mpmath's 𝓕_{1/2} (40 digits) and the textbook rates from them (Sze; Selberherr; 1.x's src/regions.js):
    n = N_c 𝓕_{1/2}(ζ_n),  p = N_v 𝓕_{1/2}(ζ_p),  a = ζ_n + ζ_p + E_g/V_T  (the affinity of e⁻ + h⁺ → 0, in RT)
    radiative  R = k n p (1 − e^{−a})
    Auger      R = (C_n n + C_p p) n p (1 − e^{−a})
    SRH        R = n p (1 − e^{−a}) / (τ_p (n + γ_n n₁) + τ_n (p + γ_p p₁)),  γ = 𝓕_{1/2}(ζ)/e^ζ,
               n₁ = p₁ = n_i = √(N_c N_v e^{−E_g/V_T}) (midgap), or n₁ = 10 N_c given (a level above the band
               edge, so that γ_n n₁ is a share of the denominator) and p₁ = n_i²/n₁
and, for a shared lattice (c_max sites, A + B → C by mass action), c_a = c_max w_a/(1 + Σw),
w_a = (c_ref,a/c_max) e^{ζ_a}, R = k c_A c_B (1 − e^{−a}), a = ζ_A + ζ_B − ζ_C (μ° = 0).
n = 5 and 20 N_c (ζ_n by mpmath's root of 𝓕_{1/2}(ζ) = 5, 20), at a = ±0.1 V/V_T.
The material's numbers are the test's own (test2/statistics.test.js), not data.js's.
Run: python3 kinetics_fd.py > kinetics_fd.ndjson"""
import json
import mpmath as mp

mp.mp.dps = 40
F = mp.mpf('96485.33212331001'); R = mp.mpf('8.31446261815324'); T = 300; VT = R * T / F
Nc, Nv, Eg = mp.mpf('47.49'), mp.mpf('51.48'), mp.mpf('1.1242')  # mol/m³ (2.86e19, 3.10e19 cm⁻³), V
k, Cn, Cp, tauN, tauP = mp.mpf('1e7'), mp.mpf('1.0e-7'), mp.mpf('3.6e-8'), mp.mpf('1e-6'), mp.mpf('3e-6')
F12 = lambda z: mp.re(-mp.polylog(1.5, -mp.exp(z)))
ni = mp.sqrt(Nc * Nv * mp.exp(-Eg / VT))
for ratio in [5, 20]:
    zn = mp.findroot(lambda z: F12(z) - ratio, 3)
    for split in [0.1, -0.1]:
        a = mp.mpf(split) / VT
        zp = a - zn - Eg / VT
        n, p = Nc * F12(zn), Nv * F12(zp)
        gn, gp = F12(zn) / mp.exp(zn), F12(zp) / mp.exp(zp)
        f = -mp.expm1(-a)
        rates = {
            'radiative': k * n * p * f,
            'auger': (Cn * n + Cp * p) * n * p * f,
            'srh': n * p * f / (tauP * (n + gn * ni) + tauN * (p + gp * ni)),
            'srhN1': n * p * f / (tauP * (n + gn * 10 * Nc) + tauN * (p + gp * ni * ni / (10 * Nc))),
        }
        print(json.dumps({'ratio': ratio, 'zn': float(zn), 'zp': float(zp), 'split': split, 'n': float(n), 'p': float(p), 'gn': float(gn),
                          **{law: float(v) for law, v in rates.items()}}))
cMax, cA, cB = mp.mpf(3000), mp.mpf(1000), mp.mpf(500)
for zA, zB, zC in [(0.7, 1.2, -0.4), (2.0, -1.0, 3.5)]:
    wA, wB = cA / cMax * mp.exp(zA), cB / cMax * mp.exp(zB)
    s = 1 + wA + wB + 800 / cMax * mp.exp(zC)
    A, B = cMax * wA / s, cMax * wB / s
    a = mp.mpf(zA) + zB - zC
    print(json.dumps({'lattice': True, 'zA': zA, 'zB': zB, 'zC': zC, 'cA': float(A), 'cB': float(B), 'rate': float(k * A * B * -mp.expm1(-a))}))
