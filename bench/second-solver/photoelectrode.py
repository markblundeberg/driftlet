"""Acid-side Nernst–Planck first integral coupled to a silicon collocation BVP."""
import numpy as np
from scipy.integrate import solve_bvp

from semiconductor import F,R,eps0
from references import boltzmann


def sweep(definition, voltages, terminal_current=False, tol=5e-6):
    T=definition["T"]
    vt=R*T/F
    eps=definition["materials"]["Si"]["epsr"]*eps0
    ni,e,h=boltzmann(definition["materials"]["Si"],T)
    epsw=78.4*eps0
    ref=e["cRef"]
    phi_i=vt*np.log(ni/ref)
    L=definition["regions"][1]["length"]
    La=definition["regions"][0]["length"]
    na=definition["regions"][1]["acceptors"]
    ca=1000.
    do=definition["materials"]["water"]["species"]["H+"]["D"]
    interface=definition["interfaces"]["acid|Si"]
    cap=interface["capacitance"]["C"]
    dip=interface["dipole"]
    k0=interface["reactions"][0]["k0"]
    sr=interface["reactions"][1]["k0"]/(e["cRef"]*h["cRef"])
    Dn,Dp=e["D"],h["D"]
    ub=-np.arcsinh(na/(2*ni))
    xm=1e-6
    k_p=F*xm*xm/(eps*vt)
    j0=1e-3
    dark_offset=(dip-phi_i)/vt
    lights=definition["light"]

    def G(x):
        return sum(l["alpha"]*l["flux"]*np.exp(-l["alpha"]*x) for l in lights.values())

    def transport(flux):
        c=np.clip(ca-flux*La/(2*do),.1,2*ca)
        phi=vt*np.log(c/ca)
        lam=np.sqrt(epsw*vt/(2*F*c))
        return c,phi,lam

    x=np.unique(np.r_[np.linspace(0,1,120),np.geomspace(2e-6,.25,105),1-np.geomspace(2e-6,.15,100)])
    y=np.vstack([ub+(dark_offset-ub)*np.exp(-x*900),x*0,x*0+1,x*0+1,x*0,x*0])
    v_prev=0.
    sn_prev=sp_prev=1.

    def go(V,light,sol=None,open=False,accuracy=None):
        nonlocal x,y,sn_prev,sp_prev
        sn=max(1.,light*1e8)
        sp=max(1.,light*1e8,np.exp(V/vt))
        y=y.copy()
        y[2]*=sn_prev/sn
        y[3]*=sp_prev/sp
        sn_prev,sp_prev=sn,sp

        def ode(x,y):
            u,field,a,b,jn,jp=y
            n0=sn*ni*np.exp(np.clip(u,-95,95))
            p0=sp*ni*np.exp(np.clip(-u,-95,95))
            n,p=n0*a,p0*b
            norm=np.maximum(n+p+2*ni,2*ni)
            R=(n*p-ni**2)/(1e-5*norm)
            return L/xm*np.array([field,k_p*(n-p+na),-xm*j0*jn/(Dn*n0),
                         -xm*j0*jp/(Dp*p0),(light*G(L*x)-R)*xm/j0,(light*G(L*x)-R)*xm/j0])

        def boundary(y0,y1,voltage):
            u,field,a,b,jn,jp=y0
            shift=voltage/vt
            D=-eps*vt*field/xm
            J_H=(jp-jn)*j0
            c,phi,lam=transport(J_H)
            psi=-2*np.arcsinh(D/(4*F*c*lam))
            K=max(0.,2*lam*np.expm1(psi/2))
            cp=max(c-J_H*K/do,1e-12)*np.exp(-psi)
            ae=c/ca*np.exp(phi/vt)
            nstar=sn*ni*np.exp(np.clip(u,-95,95))
            pstar=sp*ni*np.exp(np.clip(-u,-95,95))
            reaction=k0*nstar/e["cRef"]*(cp/ca)*(a-1/(sn*ae))
            recomb=sr*(nstar*pstar*a*b-ni**2)
            u0=(phi+vt*psi+dip-D/cap-phi_i)/vt
            return np.r_[u-u0,(J_H-reaction)/j0,jp+recomb/j0,y1[[0,2,3]]-[ub+shift,np.exp(-shift)/sn,np.exp(shift)/sp]]

        accuracy=accuracy or tol
        if open:
            calc=solve_bvp(lambda t,y,p:ode(t,y),lambda a,b,p:np.r_[boundary(a,b,p[0]),b[4]-b[5]],
                            x,y,p=[V],tol=accuracy,bc_tol=1e-8,max_nodes=12000)
        else:
            calc=solve_bvp(ode,lambda a,b:boundary(a,b,V),x,y,tol=accuracy,bc_tol=1e-8,max_nodes=12000)
        if not calc.success:
            raise RuntimeError((V,light,calc.message,np.max(calc.rms_residuals)))
        x,y=calc.x,calc.y
        return calc

    s=go(0.,0.,accuracy=2e-5)
    for brightness in np.r_[np.geomspace(1e-8,.5,32),1.]:
        s=go(0.,brightness,accuracy=2e-5)
    points=sorted(set(round(float(v),12) for v in np.r_[np.arange(.01,.571,.01),voltages,0.]))
    results={}
    for V in points:
        s=go(V,1.,accuracy=2e-5)
        if any(abs(V-q)<1e-10 for q in voltages):
            s=go(V,1.)
            results[V]=float(F*j0*(s.y[4,-1]-s.y[5,-1]))
    if terminal_current:
        s=go(V,1.,open=True,accuracy=1e-5)
        results["oc"]=float(s.p[0])
    return results
