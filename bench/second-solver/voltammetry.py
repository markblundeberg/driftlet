"""Electroneutral transport with a blocked-spectator Fe(II)/Fe(III) electrode."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

from semiconductor import F,R


def response(T, bulk, diffusivities, mu_ions, ag_offset, length, k0, protocol, times, N, tol):
    """Molar fluxes on cell faces, centered Fick/electric gradients, independent BDF."""
    z=np.array([1.,-1.,3.,2.])
    z_keep=np.array([1.,3.,2.])
    take=np.array([0,2,3])
    d=np.array(diffusivities)
    bulk=np.array(bulk)
    volt=R*T/F
    phi_right=(mu_ions[1]+R*T*np.log(bulk[1]/1000))/F+ag_offset
    E0=(mu_ions[2]-mu_ions[3])/F
    h=length/N
    x=(np.arange(N)+.5)*h

    def nets(J):
        return np.array([0.,0.,J/F,-J/F])

    def steady(J):
        w=nets(J)/d
        def rhs(t,y):
            c=y[:4]
            f=-(z@w)/(z*z@c)
            return np.r_[-w-z*c*f,f]
        p=solve_ivp(rhs,(length,0.),np.r_[bulk,phi_right/volt],rtol=1e-9,atol=1e-10,dense_output=True)
        return p

    def bv(c,phi,V):
        f=(E0+phi-V)/(2*volt)
        return F*k0/1000*(c[3]*np.exp(-f)-c[2]*np.exp(f))

    V0=protocol(0.)
    def check(J):
        data=steady(J)
        if not data.success:
            return J
        c=data.y[:4,-1]
        if min(c)<=0:
            return J
        return J-bv(c,data.y[-1,-1]*volt,V0)
    jl=-F*d[2]*bulk[2]/length*1.04
    jr=F*d[3]*bulk[3]/length*1.04
    j0=brentq(check,jl,jr,xtol=1e-12)
    initial=steady(j0).sol(x)[take]

    def currents(y,V,want_flow=True):
        c=np.empty((4,N))
        c[take]=y.reshape(3,N)
        c[1]=z_keep@c[take]
        # The boundary value is represented by a half-cell extrapolation.
        common=np.column_stack([(c[:,1:]+c[:,:-1])/2,(c[:,-1]+bulk)/2])
        dc=np.column_stack([np.diff(c)/h,(bulk-c[:,-1])*2/h])
        k=(z*z*d)@common
        A=(z*d)@dc
        left=c[:,0]
        half_res=h/2*(1/((z*z*d)@left))
        weights=np.r_[np.full(N-1,h),h/2]
        base=phi_right/volt+np.sum(weights*A/k)
        resistance=np.sum(weights/k)+half_res
        # Near x=0 the only injected ionic charge is that of the current.
        # Extrapolate with the local Nernst–Planck gradients.
        def at_wall(J):
            w=nets(J)/d
            field=-z@w/((z*z)@left)
            edge=left + (h/2)*(w+z*left*field)
            phi0=volt*(base+J/F*(resistance-half_res)-h*field/2)
            return np.maximum(edge,1e-12),phi0
        def root(j):
            edge,phi0=at_wall(j)
            return j-bv(edge,phi0,V)
        j=brentq(root,-3e3,3e3,xtol=3e-10)
        if not want_flow:
            return j
        field=(-j/F-A)/k
        Nf=-d[:,None]*(dc+z[:,None]*common*field)
        return np.column_stack([nets(j),Nf])[take]

    def ode(t,y):
        return (-np.diff(currents(y,protocol(t)),axis=1)/h).ravel()
    split=[0.,float(max(times))]
    if hasattr(protocol,"reverse") and protocol.reverse<split[-1]:
        split.insert(1,protocol.reverse)
    state=initial.ravel()
    branches=[]
    for a,b in zip(split,split[1:]):
        s=solve_ivp(ode,(a,b),state,method="BDF",rtol=tol,atol=tol*1e-4,max_step=.03,dense_output=True)
        if not s.success:
            raise RuntimeError(s.message)
        branches.append(s)
        state=s.y[:,-1]
    return np.array([currents(branches[int(len(branches)>1 and t>split[1])].sol(t),protocol(t),False) for t in times])


class Triangle:
    def __init__(self, start, stop, scan):
        self.start=start
        self.stop=stop
        self.scan=scan
        self.reverse=(stop-start)/scan

    def __call__(self,t):
        return self.start+self.scan*(t if t<=self.reverse else 2*self.reverse-t)


def diffusion_kernel(T, bulk, diffusivities, mu_ions, ag_offset, length, k0, protocol, times, step):
    """Exact planar diffusion kernel, with series solution resistance and no migration."""
    from scipy.special import polygamma

    z=np.array([1.,-1.,3.,2.])
    d=np.array(diffusivities)
    v=R*T/F
    phi=(mu_ions[1]+R*T*np.log(bulk[1]/1000))/F+ag_offset
    E=(mu_ions[2]-mu_ions[3])/F+phi
    res=length*v/(F*np.dot(z*z*d,bulk))
    steps=int(np.ceil(max(times)/step))
    t=np.linspace(0,max(times),steps+1)
    dt=t[1]
    n=np.arange(1200)+.5
    q=(np.pi*n/length)**2
    edges=[]
    for D in d[2:]:
        lam=D*q
        pref=2/length/lam
        delta=-np.expm1(-lam*dt)
        w=(np.exp(-np.outer(np.arange(steps),lam*dt))@(pref*delta))
        w[0]+=2*length/(np.pi**2*D)*polygamma(1,len(n)+.5)
        edges.append(w)
    w3,w2=edges

    def kinetics(V, c3, c2, b3, b2):
        # Solve the current's self-consistent series voltage; all coefficients stay finite.
        pref=F*k0/1000
        def root(j):
            u=(E+res*j-V)/(2*v)
            scale=abs(u)
            m,p=np.exp(-u-scale),np.exp(u-scale)
            target=(c2*m-c3*p)/(np.exp(-scale)/pref+b2*m+b3*p)
            return j-target
        return brentq(root,-1e4,1e4,xtol=1e-10)

    J=np.zeros(steps+1)
    J[0]=kinetics(protocol(0),bulk[2],bulk[3],length/(F*d[2]),length/(F*d[3]))
    c30=bulk[2]+J[0]*length/(F*d[2])
    c20=bulk[3]-J[0]*length/(F*d[3])
    delta=J.copy()
    for i in range(1,len(J)):
        past=delta[i-1:0:-1]
        c3=c30+(np.dot(w3[1:i],past)-w3[0]*J[0])/F
        c2=c20-(np.dot(w2[1:i],past)-w2[0]*J[0])/F
        J[i]=kinetics(protocol(t[i]),c3,c2,w3[0]/F,w2[0]/F)
        delta[i]=J[i]-J[0]
    return np.interp(times,t,J)
