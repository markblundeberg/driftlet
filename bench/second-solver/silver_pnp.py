"""Resolve the two unsupported AgNO3 diffuse layers in full Poisson–Nernst–Planck."""
import json
import sys

import numpy as np
from scipy.integrate import solve_bvp

from steady_exact import F,RT,vt,eps_w,ions,profile

length=20e-6
c0=10.
D=ions["Ag+"]["D"]
E0=ions["Ag+"]["mu0"]/F
pzc=E0+vt*np.log(c0/1000)
ld=np.sqrt(eps_w*RT/(2*F**2*c0))
delta=ld/length
cap=0.2
k0=2.5
alpha=0.26
Jscale=4*F*D*c0/length
edge=16*delta
sizes=np.array([edge,1-2*edge,edge])


def run(tol):
    t=np.linspace(0,1,161)
    y=np.tile(np.array([[0.],[0.],[1.],[0.]]),(3,len(t)))
    for i in range(3):
        y[4*i+3]=[0,edge,1-edge][i]+sizes[i]*t
    params=[1.,0.]

    def ode(t,y,par):
        block=[]
        for L,(u,e,a,A) in zip(sizes,y.reshape(3,4,-1)):
            mult=np.exp(u)
            block.append(L*np.array([e/delta,(par[0]*mult-a/mult)/(2*delta),
                                     4*par[1]*mult,par[0]*mult]))
        return np.vstack(block)

    def bv(U,A,V):
        reduced=(np.log(1000/c0)+U-V/vt)
        n=c0*A*np.exp(-U)
        return F*k0*(n/1000*np.exp(alpha*reduced)-np.exp(-(1-alpha)*reduced))/Jscale

    rows={}
    for k in range(41):
        V=k/400
        def bc(a,b,par):
            s=eps_w/(ld*cap)
            return np.r_[a[0]-s*a[1],V/vt-b[8]-s*b[9],a[3],b[11]-1,
                         bv(a[0],a[2],0)-par[1],bv(b[8],b[10],V)+par[1],b[:8]-a[4:]]
        sol=solve_bvp(ode,bc,t,y,p=params,tol=tol,bc_tol=1e-10,max_nodes=25000)
        if not sol.success:
            raise RuntimeError((V,sol.message,np.max(sol.rms_residuals)))
        t,y,params=sol.x,sol.y,sol.p
        if k not in (0,8,20,40):
            continue
        rows["rest" if not k else str(V)]={"V":V,"current":float(Jscale*params[1]),"nodes":t.size,
            "profiles":[],"anionInventory":float(sol.y[-1,-1]*c0*length)}
        start=0
        t2=np.linspace(0,1,401)
        for L,(u,e,a,A) in zip(sizes,sol.sol(t2).reshape(3,4,-1)):
            x=1e-6+length*(start+L*t2)
            rows["rest" if not k else str(V)]["profiles"].append(profile(x,vt*u-pzc,**{
                "Ag+":c0*a*np.exp(-u),"NO3-":c0*params[0]*np.exp(u)}))
            start+=L
    return rows


if __name__=="__main__":
    t=sys.argv[1]
    rows=run(float(t))
    with open(f"py-silverpnp-{t}.json","w") as f:
        json.dump(rows,f)
    print(t,{k:(r["current"],r["nodes"]) for k,r in rows.items()})
