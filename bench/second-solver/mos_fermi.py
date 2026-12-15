"""Poisson pressure integral with independent Fermi–Dirac quadrature."""
import json
import sys
from math import gamma
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import expit

from semiconductor import F,R,eps0

def fd(j,eta):
    return quad(lambda e:e**j*expit(eta-e),0,max(80,eta+80),epsabs=1e-13,epsrel=1e-10)[0]/gamma(j+1)

def check(r):
    d=r["definitions"][0]
    T=d["T"]
    vt=R*T/F
    material=d["materials"]["Si"]
    n,p=[material["species"][k] for k in ("e-","h+")]
    nv,nc=p["cRef"],n["cRef"]
    gap=(p["mu0"]+n["mu0"])/(R*T)
    doping=-d["regions"][0]["acceptors"]
    count=lambda en,ep:nc*fd(.5,en)-nv*fd(.5,ep)
    n0=brentq(lambda en:count(en,-gap-en)-doping,-gap-20,20)
    p0=-gap-n0
    series=1/(1/10+1/(3.9*eps0/1e-8))
    eps=material["epsr"]*eps0
    flat=vt*n0+.05
    def q(u):
        area=nc*(fd(1.5,n0+u)-fd(1.5,n0))+nv*(fd(1.5,p0-u)-fd(1.5,p0))-doping*u
        return np.sign(u)*np.sqrt(2*eps*R*T*max(0,area))
    rows=[]
    for v in (.4,2.):
        u=brentq(lambda u:flat+vt*u+q(u)/series-v,-100,120)
        csi=F*eps*(count(n0+u,p0-u)-doping)/q(u)
        cv=1/(1/series+1/csi)
        page=next(z for z in r["rows"] if z["verb"]=="solve" and abs(z["terminals"]["right"]["V"]-v)<1e-9)
        surface=page["phi"][page["region"].index(1)-1]
        rows.append({"gateV":v,"capacitance":cv,"fermiSurfaceV":vt*(n0+u),"pageSurfaceV":surface,
            "warnings":page["warnings"],"statusLine":page["status"]})
    return rows

if __name__=="__main__":
    print(json.dumps(check(json.loads(Path(sys.argv[1]).read_text())),indent=2))
