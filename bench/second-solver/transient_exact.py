"""Linear blocking-electrode transform, spherical diffusion modes, and HH equations."""
import json
import sys

import mpmath as mp
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, minimize_scalar

from semiconductor import F,R,eps0


def cap(digits):
    mp.mp.dps=digits
    T=mp.mpf("298.15")
    E=mp.mpf("78.4")*eps0
    C=mp.mpf("0.2")
    D=mp.mpf("1.5e-9")
    vol=mp.mpf("0.0001")
    a=mp.mpf("1e-6")
    c=mp.mpf(100)
    kap=mp.sqrt(2*F**2*c/(E*R*T))
    tref=mp.mpf("1e-7")

    def functions(s):
        z=s/tref
        k=mp.sqrt(kap**2+z/D)
        Z=(z/D*a/k**2+kap**2*mp.tanh(k*a)/k**3)/E
        return k,vol/2/(s*(1/C+Z))

    def field(x,s,kind):
        k,sigma=functions(s)
        f=(mp.exp(k*(x-a))-mp.exp(-k*(x+a)))/(1+mp.exp(-2*k*a))
        if kind=="c":
            return -sigma*kap**2/k*f/(2*F)
        return sigma*((s/tref/D)*x/k**2+kap**2*f/k**3)/E

    def inv(fun,t):
        return float(mp.invertlaplace(fun,mp.mpf(str(t))/tref,method="dehoog"))

    tpts=[2e-8,1e-7,3e-7,1e-6]
    # Samples bias the profile toward the wall, where the Debye layer is.
    x=np.array([0,0.3e-6,0.6e-6,0.9e-6,0.98e-6,0.995e-6,0.999e-6,1e-6])
    rows={}
    for t in tpts:
        q=inv(lambda s:functions(s)[1],t)
        j=inv(lambda s:(s/tref)*functions(s)[1],t)
        cf=[inv(lambda s:field(mp.mpf(str(a)),s,"c"),t) if a else 0.0 for a in x]
        phi=[inv(lambda s:field(mp.mpf(str(a)),s,"phi"),t) if a else 0.0 for a in x]
        rows[str(t)]={"charge":q,"current":j,
                      "profiles":[{"x":(x+1e-6).tolist(),"phi":phi,
                                   "Na+":(100+np.array(cf)).tolist(),"Cl-":(100-np.array(cf)).tolist()}]}
    return rows


def capFull():
    T=298.15
    v=R*T/F
    C=0.2
    eps=78.4*eps0
    l=1e-3
    c0=100.
    def charge(s,c):
        ld=np.sqrt(eps*R*T/(2*F**2*c))
        return 4*F*c*ld*np.sinh(s/2)
    c=c0
    for _ in range(10):
        s=brentq(lambda s:v*s+charge(s,c)/C-0.1,0,4)
        ld=np.sqrt(eps*R*T/(2*F**2*c))
        excess_salt=4*c*ld*(np.cosh(s/2)-1)
        c=c0-2*excess_salt/l
    x=np.array([0,1,2,5,10,20,50,100,1000])*1e-9
    u=4*np.arctanh(np.tanh(s/4)*np.exp(-x/ld))
    return {"charge":charge(s,c),"wallC":c*np.exp(-s),"bulk":c,
            "profiles":[{"x":(l-x[::-1]).tolist(),"phi":(v*u[::-1]).tolist(),
                         "Na+":(c*np.exp(-u[::-1])).tolist(),"Cl-":(c*np.exp(u[::-1])).tolist()}]}


def battery(modes,skin=0.):
    T=298.15
    vt=R*T/F
    radius=5.22e-6
    D=4e-15
    maxfill=63104
    k0=3.42e-6*np.sqrt(1000)*maxfill/F
    roots=np.array([brentq(lambda x:np.sin(x)-x*np.cos(x),k*np.pi,(k+0.5)*np.pi)
                    for k in range(1,modes+1)])
    inner=1-skin/radius
    norm=0.5/(1+roots*roots)
    x=np.linspace(0,1,501)

    def eigen(r):
        return np.sinc(np.outer(np.atleast_1d(r),roots)/np.pi)

    if skin:
        integ=(np.sin(roots*inner)-roots*inner*np.cos(roots*inner))/roots**3
        projection=-3*integ/((1-inner**3)*norm)
        avg_shape=-3*integ/(1-inner**3)
        shape=eigen(x)
    else:
        projection=np.cos(roots)/norm
        avg_shape=np.cos(roots)

    def make(runC,t):
        beta=(runC*0.9/3600)*radius**2/(3*D)
        mean=0.1+runC*0.9*t/3600
        dt=D*t/radius**2
        if skin:
            modefill = beta*projection*(-np.expm1(-roots**2*dt))/roots**2
            theta=mean+shape@modefill
            reaction_fill=mean+np.dot(avg_shape,modefill)
        else:
            transient=2*beta*(1+roots**2)*np.cos(roots)*np.exp(-roots**2*dt)/roots**2
            theta=mean+beta*(x*x-0.6)/2-eigen(x)@transient
            reaction_fill=float(theta[-1])
        q=beta*D*maxfill/radius
        if skin:
            q*=3*(1-inner)/(1-inner**3)
        if 0<reaction_fill<1:
            V=4-vt*np.log(reaction_fill/(1-reaction_fill))-2*vt*np.arcsinh(q/(2*k0*np.sqrt(reaction_fill*(1-reaction_fill))))
        else:
            V=-np.inf
        return V,theta,reaction_fill,mean

    rows={}
    for C in [0.2,1,5]:
        cut=brentq(lambda t:make(C,t)[0]-3.7,1,3600/C)
        observed=[t/C for t in [300,900,1800] if t/C<cut]+[cut]
        rows[f"{C:g}"]={}
        for t in observed:
            V,theta,tf,mean=make(C,t)
            key="cut" if t==cut else f"{t:g}"
            rows[f"{C:g}"][key]={"t":t,"V":V,"reactionFill":tf,"mean":mean,
                                "profiles":[{"x":(x*radius).tolist(),"Li":(theta*maxfill).tolist()}]}
    return rows


def rates(v):
    m=0.1*(v+40)
    n=0.1*(v+55)
    def ratio(x):
        near=np.abs(x)<1e-7
        return np.divide(x,-np.expm1(-x),out=np.ones_like(x),where=~near)+np.where(near,x/2,0)
    return np.array([ratio(m),0.07*np.exp(-(v+65)/20),0.1*ratio(n)]),np.array([
                     4*np.exp(-(v+65)/18),1/(np.exp(-(v+35)/10)+1),0.125*np.exp(-(v+65)/80)])


def conduct(g):
    m,h,n=g
    return np.array([120*m**3*h,36*n**4,0.3*np.ones_like(m)])


def hh(tol):
    E=np.array([50,-77,-54.387])
    a,b=rates(-65.)
    state=np.r_[-50.,a/(a+b)]
    def rhs(t,y):
        v=y[0]
        alpha,beta=rates(v)
        return np.r_[-np.dot(conduct(y[1:]),v-E),alpha*(1-y[1:])-beta*y[1:]]
    solution=solve_ivp(rhs,(0,20),state,method="DOP853",rtol=tol,atol=tol/100,dense_output=True,max_step=0.05)
    peak=minimize_scalar(lambda t:-solution.sol(t)[0],bounds=(0.5,2),method="bounded")
    rising=minimize_scalar(lambda t:-rhs(t,solution.sol(t))[0],bounds=(0.1,peak.x),method="bounded")
    t=np.linspace(0,20,10001)
    y=solution.sol(t)
    return {"spikeHeight":-peak.fun+65,"peakTimeMs":peak.x,"maxRise":-rising.fun,
            "tMs":t.tolist(),"V":y[0].tolist(),"gates":y[1:].tolist()}


def clamp(tol):
    vt=R*279.45/F
    E=1000*vt*np.log(np.array([440/50,20/400,52/450]))
    a0,b0=rates(-65.)
    a,b=rates(-10.)
    start=a0/(a0+b0)
    end=a/(a+b)
    def gates(t):
        return end+(start-end)*np.exp(-(a+b)*t)
    peak=minimize_scalar(lambda t:-conduct(gates(t))[0],bounds=(0,3),method="bounded",options={"xatol":tol})
    t=np.linspace(0,10,5001)
    g=np.array([gates(ti) for ti in t]).T
    current=conduct(g)*(-10-E)[:,None]*0.01
    return {"peak_ms":peak.x,"peak_current":float(conduct(gates(peak.x))[0]*(-10-E[0])*0.01),
            "K_10mS":float(conduct(gates(10))[1]),"tMs":t.tolist(),"gates":g.tolist(),"current":current.tolist()}


def axon(h):
    # mm, ms, mV, microampere/cm². Central second differences with flux-free ends.
    a=238e-6
    area=2/a
    D=1/0.354/(area*0.01)*1000
    N=round(60/h)
    h=60/N
    x=(np.arange(N)+0.5)*h
    E=np.array([50,-77,-54.387])[:,None]
    q10=3**((18.5-6.3)/10)
    alpha,beta=rates(-65.)
    y0=np.tile(np.r_[-65,alpha/(alpha+beta)][:,None],(1,N))
    inj=30000/area*100*np.maximum(0,np.minimum(1,1/h-np.arange(N)))
    def ode(t,y,step):
        y=y.reshape(4,N)
        v=y[0]
        d2=np.diff(np.r_[0,np.diff(v),0])/h**2
        alpha,beta=rates(v)
        return np.vstack([D*d2-np.sum(conduct(y[1:])*(v-E),axis=0)+step*inj,
                         q10*(alpha*(1-y[1:])-beta*y[1:])]).ravel()
    t=np.linspace(0,4,2001)
    kick=solve_ivp(lambda t,y:ode(t,y,1),(0,0.2),y0.ravel(),method="DOP853",rtol=1e-8,atol=1e-10,dense_output=True,max_step=h*h/D)
    run=solve_ivp(lambda t,y:ode(t,y,0),(0.2,4),kick.y[:,-1],method="DOP853",rtol=1e-8,atol=1e-10,dense_output=True,max_step=h*h/D)
    v=np.hstack([kick.sol(t[t<.2])[:N],run.sol(t[t>=.2])[:N]])
    traces=np.array([np.interp(d,x,vv) for vv in v.T for d in (20,40)]).reshape(-1,2).T
    crossing=[np.interp(0,w[(k:=np.where(w>0)[0][0])-1:k+1],t[k-1:k+1]) for w in traces]
    return {"speed":20/(crossing[1]-crossing[0]),"tMs":t.tolist(),"probes":traces.tolist(),
            "x":x.tolist(),"V":v[:,-1].tolist()}


if __name__=="__main__":
    name,args=sys.argv[1],sys.argv[2:]
    x=float(args[0])
    funcs={"cap":lambda:cap(int(x)),"capFull":capFull,"battery":lambda:battery(int(x),float(args[1]) if len(args)>1 else 0),
           "hh":lambda:hh(x),"clamp":lambda:clamp(x),"axon":lambda:axon(x)}
    rows=funcs[name]()
    with open("py-"+"-".join([name,*args])+".json","w") as file:
        json.dump(rows,file)
    print(name,args,{k:v for k,v in rows.items() if np.isscalar(v)})
