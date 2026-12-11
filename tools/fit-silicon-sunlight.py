#!/usr/bin/env python3
"""Print the silicon light table and rebuild its validation fixture.

Run from the repo root with NumPy and SciPy (only needed to regenerate the data):
  python3 tools/fit-silicon-sunlight.py /path/to/ASTMG173.csv /path/to/Green-2008.yml

Inputs:
  https://github.com/pvlib/pvlib-python/blob/v0.13.1/pvlib/data/ASTMG173.csv
  https://github.com/polyanskiy/refractiveindex.info-database/blob/main/database/data/main/Si/nk/Green-2008.yml
"""

import argparse
import json
from pathlib import Path
import re

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.optimize import least_squares

H, C, Q, NA = 6.62607015e-34, 299792458, 1.602176634e-19, 6.02214076e23
PHOTONS = 1e-9 / (H * C * NA)  # I(λ) × λ in nm to mol/(m²·s·nm)
CUTOFF = H * C * 1e9 / (Q * 1.12)  # nominal silicon optical edge, nm


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("g173", type=Path)
    parser.add_argument("green", type=Path)
    args = parser.parse_args()
    nm, irradiance = np.loadtxt(args.g173, delimiter=",", skiprows=2, usecols=(0, 2)).T
    green = np.array(re.findall(r"^\s+([\d.e+-]+)\s+([\d.e+-]+)\s+([\d.e+-]+)$",
                                args.green.read_text(), re.M), dtype=float)
    green_nm = green[:, 0] * 1000
    log_alpha = np.log(4 * np.pi * green[:, 2] / (green_nm * 1e-9))
    knots = np.unique(np.r_[nm, green_nm])
    nodes, weights = leggauss(8)

    def sample(lo, hi):
        # I is linear and α log-linear. Integrate separately between every source knot.
        edges = np.r_[lo, knots[(lo < knots) & (knots < hi)], hi]
        mid = (edges[1:] + edges[:-1]) / 2
        half = np.diff(edges) / 2
        x = (mid[:, None] + half[:, None] * nodes).ravel()
        power = np.interp(x, nm, irradiance) * (half[:, None] * weights).ravel()
        return power, power * x * PHOTONS, np.interp(x, green_nm, log_alpha)

    def band_integrals(edges):
        # Exact I and Iλ integrals, since I is linear within each ASTM interval.
        cuts = np.clip(edges[:, None], nm[:-1], nm[1:])
        width = cuts - nm[:-1]
        slope = np.diff(irradiance) / np.diff(nm)
        power = width * (irradiance[:-1] + slope * width / 2)
        moment = nm[:-1] * power + width**2 * (irradiance[:-1] / 2 + slope * width / 3)
        return np.diff(moment.sum(axis=1)) * PHOTONS, np.diff(power.sum(axis=1))

    power, photons, logs = sample(nm[0], CUTOFF)
    alpha = np.exp(logs)

    def absorption(depths):
        return -np.expm1(-np.outer(depths, alpha))

    depths = np.geomspace(1e-8, 1e-3, 101)
    full = np.sum(absorption(depths) * photons, axis=1)

    def model(parameters):
        edges = np.r_[nm[0], parameters[:4], CUTOFF]
        alphas = np.exp(parameters[4:])
        flux, powers = band_integrals(edges)
        total = -np.sum(np.expm1(-np.outer(depths, alphas)) * flux, axis=1)
        return edges, flux, alphas, powers, total

    fit = least_squares(lambda p: np.log(model(p)[-1] / full),
                        np.r_[[400, 500, 680, 950], np.log([3e7, 2e6, 4e5, 6e4, 3e3])],
                        x_scale=[30] * 4 + [0.3] * 5,
                        bounds=(np.r_[[350, 425, 575, 875], [0] * 5],
                                np.r_[[425, 575, 875, 1050], [30] * 5]))
    if not fit.success:
        raise RuntimeError(fit.message)
    edges, flux, alphas, powers, total = model(fit.x)
    incident = band_integrals(nm[[0, -1]])[1][0]
    print("Band edges (nm):", ", ".join(f"{edge:.2f}" for edge in edges))
    print(f"Maximum relative slab error on the fit grid: {np.max(np.abs(total / full - 1)):.3%}")
    print(f"Incident power (W/m²): {incident:.12f}")
    print("Rows [flux (mol/(m²·s)), α (1/m), incident power (W/m²)]:")
    for i, (f, a, p) in enumerate(zip(flux, alphas, powers), start=1):
        print(f"    sun{i}: [{f:.12g}, {a:.12g}, {p:.12g}],")

    # The fixture uses only the raw optical tables. The slab grid is offset from the fit grid
    # except at the endpoints. Narrow beams use the photon-weighted mean of log α in each bin.
    validation_depths = np.geomspace(1e-8, 1e-3, 82)
    slabs = np.column_stack((validation_depths, np.sum(absorption(validation_depths) * photons, axis=1)))
    fine_edges = np.r_[np.arange(nm[0], CUTOFF, 10), CUTOFF]
    fine_beams = []
    for lo, hi in zip(fine_edges[:-1], fine_edges[1:]):
        _, ph, la = sample(lo, hi)
        fine_beams.append([ph.sum(), np.exp(np.average(la, weights=ph))])

    # The page prices thermalised pairs at the material's 300 K gap, 1.1242 eV.
    absorbed = absorption(np.array([60.5e-6, 1000.5e-6]))
    power_absorbed, photons_absorbed = absorbed @ power, absorbed @ photons
    thermalised = power_absorbed - photons_absorbed * (1.1242 * Q * NA)
    below_gap = incident - power.sum()
    optical = np.column_stack((power_absorbed, power.sum() - power_absorbed, thermalised))
    fixture = Path(__file__).resolve().parents[1] / "test/fixtures/silicon-sunlight.json"

    def rows(values):
        return ",\n".join("    [" + ", ".join(f"{x:.12g}" for x in row) + "]" for row in values)

    fixture.write_text(
        '{\n  "slabs": [\n' + rows(slabs) + '\n  ],\n'
        '  "fineBeams": [\n' + rows(fine_beams) + '\n  ],\n'
        f'  "incident": {incident:.12g},\n  "belowGap": {below_gap:.12g},\n'
        '  "optical": [\n' + rows(optical) + '\n  ]\n}\n'
    )


if __name__ == "__main__":
    main()
