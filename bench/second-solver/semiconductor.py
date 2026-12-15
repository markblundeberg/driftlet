"""Independent 1D Poisson/drift-diffusion collocation in electrochemical coordinates."""
import json
import os
import sys

import numpy as np
from scipy.integrate import solve_bvp

data = json.load(open(os.environ.get("DRIFTLET_SOLVER_DATA", "data.json")))
F, R, eps0 = (data[k] for k in ("F", "R", "EPS0"))
vt = R * 300 / F
eps = data["epsr"] * eps0
n0, p0 = (data["si"][k]["cRef"] for k in ("e-", "h+"))
Dn, Dp = (data["si"][k]["D"] for k in ("e-", "h+"))
ni = np.sqrt(n0 * p0 * np.exp(-data["si"]["h+"]["mu0"] / (R * 300)))
phi_i = vt * np.log(ni / n0)
micron = 1e-6
poisson = F * micron**2 / (eps * vt)
density = lambda per_cm3: per_cm3 * 1e6 / 6.02214076e23


def carriers(u, wn, wp):
    return ni * np.exp(np.clip(u + wn, -95, 95)), ni * np.exp(np.clip(-u + wp, -95, 95))


def recombination(n, p, wn, wp, tau):
    return ni**2 * np.expm1(np.clip(wn + wp, -100, 100)) / (tau * (n + p + 2 * ni))


def light_rate(x):
    return sum(b["flux"] * b["alpha"] * np.exp(-b["alpha"] * x * micron)
               for b in data["light"].values())


def contacts(doping):
    return np.arcsinh(doping / (2 * ni))


def initial_grid():
    return np.unique(np.r_[np.linspace(0, 1, 141), np.geomspace(3e-5, 0.15, 55),
                           1 - np.geomspace(3e-5, 0.15, 55)])


def checked(fun, bc, x, y, tol, params=None):
    s = solve_bvp(fun, bc, x, y, tol=tol, bc_tol=max(1e-10, tol * 0.01),
                  max_nodes=15000, p=params)
    if not s.success:
        raise RuntimeError((s.message, s.x.size, np.max(s.rms_residuals)))
    return s


def dember(tol,suns=1.):
    L=2e-6
    tau=1e-8
    j0=Dn*ni/L

    def ode(t,y,multiple):
        n,p,field,j=y
        source=multiple*30*np.exp(-2*t)-ni*(n*p-1)/(tau*(n+p+2))
        return np.array([n*field-j, -p*field-Dn/Dp*j,
                         F*L**2*ni/(eps*vt)*(n-p), L*source/j0])

    def bc(a,b):
        return [a[2],b[2],a[3],b[3]]

    x=initial_grid()
    y=np.vstack([np.ones_like(x),np.ones_like(x),0*x,0*x])
    for multiple in np.geomspace(1e-3,suns,20):
        s=checked(lambda t,y:ode(t,y,multiple),bc,x,y,tol)
        x,y=s.x,s.y
    q=np.linspace(0,1,401)
    n,p,field,j=s.sol(q)
    u=np.log(n[0])+s.sol.antiderivative()(q)[2]-s.sol.antiderivative()(0)[2]
    wn=np.log(n)-u
    from scipy.integrate import simpson
    return {"V":float(-vt*wn[-1]), "phiSpan":float(vt*(u[-1]-u[0])),
            "chargeIntegral":float(ni*simpson(p-n,x=L*q)), "nodes":int(s.x.size),
            "residual":float(np.max(s.rms_residuals)),
            "profiles":[{"x":(L*q).tolist(),"phi":(phi_i+vt*u).tolist(),
                         "e-":(ni*n).tolist(),"h+":(ni*p).tolist()}]}
