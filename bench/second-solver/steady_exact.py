"""First integrals and ODE shooting, with no grid flux formulas."""
import json
import os
import sys

import numpy as np
from scipy.integrate import quad, solve_bvp, solve_ivp
from scipy.optimize import brentq, least_squares
from scipy.special import lambertw

from semiconductor import F, R, eps0, eps, vt as vt_si, ni, phi_i, density

data = json.load(open(os.environ.get("DRIFTLET_SOLVER_DATA", "data.json")))
ions = data["IONS"]
T = 298.15
RT = R * T
vt = RT / F
eps_w = 78.4 * eps0


def profile(x, phi, **species):
    return {"x":np.asarray(x).tolist(), "phi":np.asarray(phi).tolist(),
            **{k:np.asarray(v).tolist() for k,v in species.items()}}


def silicon_pressure(u, n, p):
    if abs(u) < 1e-3:
        return u*u*((n+p)*(0.5+u*u/24+u**4/720)+(n-p)*(u/6+u**3/120))
    return n*(np.expm1(u)-u)+p*(np.expm1(-u)+u)


def mos(tol):
    p = ((A:=density(1e17)) + np.hypot(A,2*ni))/2
    n = ni**2/p
    bulk = phi_i + vt_si*np.log(n/ni)
    Vfb = 0.05 + bulk
    series = 1/(1/10 + 1/(3.9*eps0/1e-8))

    def charge(u):
        return np.sign(u)*np.sqrt(2*eps*R*300*silicon_pressure(u,n,p))

    def capacitance(u):
        if abs(u) < 1e-8:
            return np.sqrt(eps*F*(n+p)/vt_si)
        return eps*F*(n*np.expm1(u)-p*np.expm1(-u))/charge(u)

    rows={}
    for label,V in zip(["-2","flat","0","0.4","2"],[-2,Vfb,0,0.4,2]):
        u=brentq(lambda u:Vfb+vt_si*u+charge(u)/series-V,-100,100,xtol=tol)
        C=1/(1/series+1/capacitance(u))
        x=np.r_[np.linspace(0,0.9,200),1-np.geomspace(0.1,1e-6,200),1.]
        s=solve_ivp(lambda t,u: [-charge(u[0])*1e-6/(eps*vt_si)], [0,1],[u],
                    rtol=tol,atol=tol*1e-3,dense_output=True)
        U=s.sol(1-x)[0]
        rows[label]={"C":float(C),"V":float(V),"charge":float(charge(u)),
                     "profiles":[profile(x*1e-6,bulk+vt_si*U,**{"e-":n*np.exp(U),"h+":p*np.exp(-U)})]}
    return rows


def tft(tol):
    C=0.001
    film=2e-8
    length=1e-5
    mu=1e-3
    W=1e-4

    def q(v):
        return float(C*vt_si*lambertw((F*film*46)/(C*vt_si)*np.exp((2-0.3-v)/vt_si)).real)

    def integral(a,b):
        return quad(q,a,b,epsabs=tol,epsrel=tol)[0]

    rows={}
    for v in [0.1,0.5,1.,1.5,2.,3.]:
        total=integral(0,v)
        x=np.linspace(0,1,401)
        vlocal=np.array([brentq(lambda w:integral(0,w)-xt*total,0,v,xtol=tol) for xt in x])
        Q=np.array([q(w) for w in vlocal])
        rows[f"{v:g}"]={"current":mu*W/length*total,"V":v,"profiles":[profile(x*length,1.7-Q/C,**{"e-":Q/(F*film)})]}
    return rows


def junction(tol):
    Dp,Dm=[ions[s]["D"] for s in ("H+","Cl-")]
    beta=(Dp-Dm)/(Dp+Dm)
    bjerrum=F**2/(4*np.pi*eps_w*RT*6.02214076e23)
    A=bjerrum*np.sqrt(2*F**2/(eps_w*RT))/2
    rows={}
    for nonideal,label in [(False,"false"),(True,"true")]:
        a=A*nonideal
        g=lambda c: c-a*c**1.5/3
        la=lambda c: np.log(c)-a*np.sqrt(c)
        v=-(1+beta)*vt*(la(10)-la(1))
        # Cl- sets the left terminal gauge. Its standard molar energy enters only this offset.
        phi0=ions["Cl-"]["mu0"]/F+vt*(la(1)-np.log(1000))
        profiles=[]
        for k in [0,1]:
            x=np.linspace(k*0.002,(k+1)*0.002,401)
            c=np.array([brentq(lambda c:g(c)-(g(1)+(g(10)-g(1))*t/0.004),1,10,xtol=tol) for t in x])
            profiles.append(profile(x,phi0-beta*vt*(la(c)-la(1)),**{"H+":c,"Cl-":c}))
        rows[label]={"V":v,"profiles":profiles}
    return rows


def membrane(tol):
    L, M, X = 1e-4, 180e-6, 1000.
    Dp,Dm=[ions[s]["D"] for s in ("Na+","Cl-")]
    q=np.linspace(0,1,201)

    def solution(log_face):
        left=np.exp(log_face)
        right=110-left
        c_a,c_b=[2*c*c/(np.hypot(X,2*c)+X) for c in (left,right)]
        S=2*(10-left)/L

        def ode(t,y,par):
            c=y[0]
            B=par[0]/L
            return np.array([-10*M*(S*c+B*X)/(2*c+X)])
        def bc(a,b,par):
            return [a[0]-c_a,b[0]-c_b]
        s=solve_bvp(ode,bc,q,np.array([c_a+q*(c_b-c_a)]),
                    p=[-(c_b-c_a)*L/(10*M)],tol=tol,bc_tol=tol,max_nodes=10000)
        if not s.success:
            raise RuntimeError(s.message)
        B=s.p[0]/L
        A=S-B
        J=F*(Dp*A-Dm*B)
        field=lambda x: 10*(B-A)/(2*s.sol(x)[0]+X)
        vm=M*quad(field,0,1,epsabs=tol,epsrel=tol)[0]
        donnan=lambda c: -np.arcsinh(X/(2*c))
        water=lambda c0,c1: (B-A)*L/2*np.log1p((c1-c0)/c0)/(c1-c0) if c1!=c0 else (B-A)*L/(2*c0)
        VL=water(10,left)
        VR=water(right,100)
        total=VL+donnan(left)+vm-donnan(right)+VR
        return -vt*total,J,s,A,B,VL,VR,donnan(left),donnan(right),left,right

    rows={}
    for V in [None,0,0.1,0.2,0.3,0.5,1.]:
        bracket=(-33,np.log(90))
        where=brentq(lambda u: (solution(u)[1] if V is None else solution(u)[0]-V),*bracket,xtol=tol)
        v,J,s,A,B,VL,VR,dl,dr,left,right=solution(where)
        c_l=10+(left-10)*q
        c_r=right+(100-right)*q
        c_m=s.sol(q)[0]
        f=lambda c:{"Na+":c,"Cl-":c}
        lphi=lambda c,c0,delta: delta*np.log(c/c0)/np.log(c[-1]/c0) if abs(c[-1]-c0)>1e-12 else delta*q
        u_m=np.array([M*quad(lambda t:10*(B-A)/(2*s.sol(t)[0]+X),0,a,epsabs=tol)[0] for a in q])
        profiles=[profile(L*q,v+vt*lphi(c_l,10,VL),**f(c_l)),
                  profile(L+M*q,v+vt*(VL+dl+u_m),**{"Na+":c_m+X,"Cl-":c_m}),
                  profile(L+M+L*q,vt*(-VR+lphi(c_r,right,VR)),**f(c_r))]
        rows["rest" if V is None else f"{V:g}"]={"V":v,"current":J,"flux":[Dp*A,Dm*B],
                                                 "faceC":left,"profiles":profiles}
    return rows


def supported(tol):
    species=["H+","Cl-","Fe3+","Fe2+"]
    z,D,mu=np.array([[ions[k][name] for k in species] for name in ("z","D","mu0")])
    bulk=np.array([500.,535.,5.,10.])
    L=20e-6
    ref=(mu[1]+RT*np.log(bulk[1]/1000))/F+data["AgAgCl"]["offset"]
    E0=(mu[2]-mu[3])/F
    rest=ref+E0+vt*np.log(bulk[2]/bulk[3])

    def shot(J):
        flux=np.array([0,0,1,-1.])*J/F
        w=flux/D

        def ode(t,y):
            c=y[:4]
            field=-np.dot(z,w)/np.dot(z*z,c)
            return L*np.r_[-w-z*c*field,field]
        s=solve_ivp(ode,[1,0],np.r_[bulk,ref/vt],rtol=tol,atol=tol/10,dense_output=True)
        if not s.success:
            raise RuntimeError(s.message)
        return s

    def J_model(J,V):
        s=shot(J)
        c=s.y[:, -1]
        a0=(E0+vt*c[4]-V)/vt
        return -F*0.05*(c[2]*np.exp(a0/2)-c[3]*np.exp(-a0/2))/1000

    rows={}
    for eta in [0,0.02,0.1,0.2]:
        V=rest+eta
        J=brentq(lambda j:j-J_model(j,V),-5,38,xtol=tol) if eta else 0
        x=np.linspace(0,1,401)
        c=shot(J).sol(x)
        rows["rest" if eta==0 else str(eta)]={"current":J,"V":V,
            "profiles":[profile(1e-6+L*x,vt*c[-1],**dict(zip(species,c[:4])))]}
    return rows


def unsupported(tol, layers=True, draw_gathered=True):
    """Binary salt with blocked anion and charge/excess at both Stern faces."""
    C,L,c0=0.2,20e-6,10.
    D=ions["Ag+"]["D"]
    E0=ions["Ag+"]["mu0"]/F
    pzc=E0+vt*np.log(c0/1000)
    Jscale=4*F*D*c0/L
    alpha=0.26

    def layers_state(c,s):
        ld=np.sqrt(eps_w*RT/(2*F**2*c))
        sigma=4*F*c*ld*np.sinh(s/2)
        anion_excess=2*c*ld*np.expm1(s/2)
        resistance=2*ld*np.expm1(s/2)
        return sigma,anion_excess,resistance

    def state(par,V):
        bulk,h,phi_l,sl,sr=par
        j=bulk*np.tanh(h)
        c=np.array([bulk-j,bulk+j])*c0
        aphi=np.array([phi_l,phi_l+np.log(c[1]/c[0])])
        phi=vt*aphi-pzc
        J=j*Jscale
        current_out=np.array([-J,J])
        E=np.array([0,V])
        s=np.array([sl,sr])
        sigma,excl,K=layers_state(c,s)
        if not layers:
            sigma=excl=K=np.zeros(2)
        if not draw_gathered:
            K=np.maximum(K,0)
        corrected=c+current_out/(F*D)*K
        cplane=corrected*np.exp(-s)
        a0=(E0+phi+vt*s-E)/vt
        reduction=F*2.5*(cplane/1000*np.exp(alpha*a0)-np.exp(-(1-alpha)*a0))
        stern=(E-pzc-phi-vt*s)-sigma/C
        if not layers:
            stern=vt*s
        return np.r_[bulk+sum(excl)/(c0*L)-1, stern/vt,
                     (reduction+current_out)/Jscale],(c,phi,J,sigma,s,excl)

    rows={}
    seed=[1,0,0,0,0]
    for k in range(41):
        V=k/400
        solved=least_squares(lambda p:state(p,V)[0],seed,xtol=tol,ftol=tol,gtol=tol,
                             bounds=([0.9,-2,-4,-2,-2],[1.1,2,4,2,2]),x_scale="jac")
        if np.max(np.abs(solved.fun))>1e-8:
            raise RuntimeError((V,solved.message,solved.x,solved.fun))
        seed=solved.x
        if k not in (0,8,20,40):
            continue
        c,phi,J,sigma,s,excl=state(seed,V)[1]
        x=np.linspace(0,1,401)
        cs=c[0]+x*(c[1]-c[0])
        rows["rest" if V==0 else str(V)]={"V":V,"current":float(J),"surfaceCharge":sigma.tolist(),
            "psi":(vt*s).tolist(),"anionInventory":float(L*np.mean(c)+sum(excl)),
            "profiles":[profile(1e-6+L*x,phi[0]+vt*np.log(cs/c[0]),**{"Ag+":cs,"NO3-":cs})]}
    return rows


if __name__=="__main__":
    name,raw_tol=sys.argv[1:]
    tol=float(raw_tol)
    model={"mos":mos,"tft":tft,"junction":junction,"membrane":membrane,
           "supported":supported,"unsupported":unsupported,
           "unsupported_nodraw":lambda t:unsupported(t,True,False),
           "unsupported_bare":lambda t:unsupported(t,False)}[name]
    rows=model(tol)
    with open(f"py-{name}-{raw_tol}.json","w") as handle:
        json.dump(rows,handle)
    print(name,raw_tol,{k:(r.get("current"),r.get("V"),r.get("C")) for k,r in rows.items()})
