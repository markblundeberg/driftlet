"""Spherical Galerkin diffusion with spatially varying local Butler–Volmer draw."""
import json
import sys

import numpy as np
from scipy.integrate import solve_ivp
from scipy.sparse import diags, lil_matrix

from semiconductor import F,R

radius=5.22e-6
D=4e-15
c_max=63104
theta0=0.1
vt=R*298.15/F
k0=3.42e-6*np.sqrt(1000)*c_max/F


def mesh(f,skin):
    edge=1-skin/radius
    # Partition the interior, graded approach, and reaction shell.
    interior=np.linspace(0,0.9*edge,80*f+1)
    near=edge*(1-np.geomspace(5e-5,0.1,15*f))[::-1]
    shell=np.linspace(edge,1,6*f+1)
    return np.r_[interior,near[1:],shell]


def materials(x,skin):
    n=len(x)
    M=np.zeros(n)
    diag=np.zeros(n)
    off=np.zeros(n-1)
    Sdiag=np.zeros(n)
    Soff=np.zeros(n-1)
    edge=1-skin/radius
    c,weight=np.polynomial.legendre.leggauss(4)
    values=np.vstack([(1-c)/2,(1+c)/2])
    for k,(a,b) in enumerate(zip(x[:-1],x[1:])):
        h=b-a
        r=(a+b+c*h)/2
        wt=weight*r*r*h/2
        mass=(values*wt)@values.T
        stiffness=wt.sum()/h**2
        M[k:k+2]+=mass.sum(axis=1)
        diag[k:k+2]+=stiffness
        off[k]=-stiffness
        if a>=edge:
            Sdiag[k:k+2]+=np.diag(mass)
            Soff[k]=mass[0,1]
    return M,diags([off,diag,off],[-1,0,1],format="csc"),diags([Soff,Sdiag,Soff],[-1,0,1],format="csc")


def model(f,rtol,skin):
    x=mesh(f,skin)
    N=len(x)
    M,K,S=materials(x,skin)
    Sone=np.asarray(S.sum(axis=1)).ravel()
    sw=np.flatnonzero(Sone)
    Svol=Sone.sum()
    kappa=k0/(c_max*skin)
    Li=np.full(N,theta0)
    pattern=lil_matrix(K.shape,dtype=bool)
    pattern[:,:]=K.astype(bool)
    pattern[np.ix_(sw,sw)]=True

    def run(C):
        q=C*(1-theta0)*c_max*radius/(3*3600)
        u=q*skin/(radius*k0*Svol)
        def reaction(y):
            mean=np.dot(Sone,y)/Svol
            a=(u+np.sqrt(u*u+4*mean*(1-mean)))/(2*(1-mean))
            return a,4-2*vt*np.log(a)
        def ode(t,y):
            a,_=reaction(y)
            return (-(D/radius**2)*(K@y)+kappa*(a*Sone-(a+1/a)*(S@y)))/M
        def event(t,y):
            if np.dot(Sone,y)/Svol>=1:
                return -1
            return reaction(y)[1]-3.7
        event.terminal=True
        event.direction=-1
        s=solve_ivp(ode,(0,3580/C),Li,method="BDF",dense_output=True,
                    rtol=rtol,atol=rtol*0.01,max_step=20/C,events=event,jac_sparsity=pattern.tocsc())
        if not s.success or not s.t_events[0].size:
            raise RuntimeError((s.message,C))
        cut=float(s.t_events[0][0])
        out={}
        for t in [a/C for a in (300,900,1800) if a/C<cut]+[cut]:
            y=s.sol(t)
            _,V=reaction(y)
            key="cut" if t==cut else f"{t:g}"
            out[key]={"t":t,"V":float(V),"mean":float(3*(M@y)),"nodes":N,
                      "profiles":[{"x":(x*radius).tolist(),"Li":(c_max*y).tolist()}]}
        return out

    return {f"{C:g}":run(C) for C in (0.2,1,5)}


if __name__=="__main__":
    f,tol,skin=sys.argv[1:]
    rows=model(int(f),float(tol),float(skin))
    with open(f"py-batteryfem-{f}-{tol}-{skin}.json","w") as out:
        json.dump(rows,out)
    print(f,tol,skin,{k:(v["cut"]["t"],v["cut"]["nodes"]) for k,v in rows.items()})
