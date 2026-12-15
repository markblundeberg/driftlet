"""Independent reference equations for the documentation-grid audit."""
import numpy as np
from scipy.integrate import quad, simpson, solve_bvp, solve_ivp
from scipy.optimize import brentq, least_squares
from scipy.sparse import diags

from semiconductor import F, R, eps0, density
from steady_exact import silicon_pressure

T_WATER = 298.15
VT = R*T_WATER/F


def boltzmann(material, T):
    n,p=(material["species"][name] for name in ("e-","h+"))
    ni=np.sqrt(n["cRef"]*p["cRef"]*np.exp(-(n["mu0"]+p["mu0"])/(R*T)))
    return ni,n,p


def scld(biases, trapped, tol):
    """Poisson and the log of the mobile hole density with constant hole flux."""
    T=300.
    v=R*T/F
    nv,nt=density(1e21),density(1e17)
    L=100e-9
    D=1e-8*v
    factor=F*nv*L*L/(3*eps0*v)
    p1_over_nv=np.exp(-.45/v)

    def ode(t,y,p):
        u,field,g=y
        c=np.exp(np.clip(g,-80,35))
        filled=nt/nv*(c/(c+p1_over_nv) if trapped else .5)
        return np.array([field,-factor*(c+filled),-field-p[0]/c])

    def jac(t,y,p):
        u,field,g=y
        c=np.exp(np.clip(g,-80,35))
        carry=nt/nv*c*p1_over_nv/(c+p1_over_nv)**2 if trapped else 0
        mat=np.zeros((3,3,len(t)))
        val=np.zeros((3,1,len(t)))
        mat[0,1]=1
        mat[1,2]=-factor*(c+carry)
        mat[2,1]=-1
        mat[2,2]=p[0]/c
        val[2,0]=-1/c
        return mat,val

    x=np.unique(np.r_[np.linspace(0,1,201),np.geomspace(1e-6,.12,70),1-np.geomspace(1e-6,.12,70)])
    u=2*np.log1p(np.sqrt(factor/2)*x)
    u += x*(.5/v-u[-1])
    y=np.vstack([u,np.gradient(u,x),-u])
    par=[0.]
    rows={}
    old=0.
    biases=sorted(set(biases))
    for voltage in sorted(set(biases)|set(np.linspace(0,max(biases),int(max(biases)*30)+1))):
        if voltage-old < 1e-10 and voltage!=0:
            continue
        shift=(voltage-old)/v
        y[0]+=(1-x)*shift
        y[1]-=shift
        def boundary(a,b,p):
            return np.array([a[0]-voltage/v,b[0]-.5/v,a[2],b[2]+.5/v])
        sol=solve_bvp(ode,boundary,x,y,p=par,fun_jac=jac,tol=tol,bc_tol=1e-9,max_nodes=22000)
        if not sol.success:
            raise RuntimeError((voltage,sol.message,np.max(sol.rms_residuals)))
        if voltage in biases:
            rows[voltage]=(F*D*nv/L*sol.p[0],float(sol.x.size))
        x,y,par=sol.x,sol.y,sol.p
        old=voltage
    return rows


def lamp(light,times, tol=1e-10):
    """Uniform root and one-variable concentration ODE including Auger."""
    from semiconductor import ni
    accept=density(1e15)
    tau_n,tau_p=10e-6,1e-6
    na=6.02214076e23
    Cn,Cp=(np.array([2.8e-31,9.9e-32])*1e-12*na**2)
    generation=light*density(1e17)/(tau_n+tau_p)
    def recomb(n):
        p=n+accept
        return (n*p-ni**2)*(1/(tau_p*(n+ni)+tau_n*(p+ni))+(Cn*n+Cp*p))
    start=brentq(lambda n:recomb(n)-generation,0,100000,xtol=1e-14)
    sol=solve_ivp(lambda t,y:-recomb(y),[0,max(times)],[start],rtol=tol,atol=tol*1e-9,t_eval=times)
    n=sol.y[0]
    return R*300/F*np.log(n*(n+accept)/ni**2)


def pb_semiconductor(V,T,material,dop,side,c_series=None,eps_water=None,salt=None,alignment=None):
    v=R*T/F
    ni,nref,pref=boltzmann(material,T)
    eps=eps0*material["epsr"]
    maj=(abs(dop)+np.hypot(dop,2*ni))/2
    n,p=(maj,ni**2/maj) if dop>0 else (ni**2/maj,maj)
    phi_b=v*np.log(n/nref["cRef"])+nref["mu0"]/F
    if alignment is not None:
        flat=-alignment-phi_b
    else:
        flat=side+phi_b

    def charge(u):
        return np.sign(u)*np.sqrt(2*eps*R*T*silicon_pressure(u,n,p))

    def cap(u):
        if abs(u)<1e-8:
            return np.sqrt(eps*F*(n+p)/v)
        return eps*F*(n*np.expm1(u)-p*np.expm1(-u))/charge(u)
    drive=V-flat
    if c_series:
        u=brentq(lambda u:v*u+charge(u)/c_series-drive,-100,100,xtol=1e-12)
        return 1/(1/cap(u)+1/c_series),charge(u),flat
    cd=np.sqrt(2*eps_water*F*salt/v)
    dlayer=lambda q:2*v*np.arcsinh(q/(2*v*cd))
    u=brentq(lambda u:-v*u+dlayer(-charge(u))-drive,-120,120,xtol=1e-12)
    q=-charge(u)
    ce=cd*np.hypot(1,q/(2*v*cd))
    return 1/(1/cap(u)+1/ce),q,flat


def debye_salt_junction(c_left,c_right,nonideal,Dp,Dm):
    beta=(Dp-Dm)/(Dp+Dm)
    eps=78.4*eps0
    lB=F**2/(4*np.pi*eps*R*T_WATER*6.02214076e23)
    coeff=(lB/2)*np.sqrt(2*F**2/(eps*R*T_WATER))*nonideal
    chemical=np.log(c_right/c_left)-coeff*(np.sqrt(c_right)-np.sqrt(c_left))
    return -(1+beta)*VT*chemical


def gcs(v,salt,cap,epsr):
    cd=np.sqrt(2*epsr*eps0*F*salt/VT)
    psi=brentq(lambda x:x+2*VT*cd*np.sinh(x/(2*VT))/cap-v,-1.5,1.5,xtol=1e-15)
    q=2*VT*cd*np.sinh(psi/(2*VT))
    return q,1/(1/cap+1/(cd*np.cosh(psi/(2*VT))))


def electrolyte(J,L,t=np.inf,prior_slope=0.,n=1200):
    """Constant-current EN transport with fixed end gradients and anion inventory."""
    Dp,Dm=4e-11,8e-11
    center=1000.
    diffusion=2*Dp*Dm/(Dp+Dm)
    g=J/(2*F*Dp)
    m=np.arange(1,n,2)
    coeff=4*(g-prior_slope)*L*np.exp(-m*m*np.pi**2*diffusion*t/L**2)/(m*np.pi)**2

    def c(x):
        x=np.atleast_1d(x)
        return center+g*(x-.5)*L + np.cos(np.outer(x,m)*np.pi)@coeff

    left,right=c([0.,1.])
    if left<=0 or right<=0:
        return None,float(left),float(right)
    if np.isinf(t):
        v=2*VT*np.log(right/left)
    else:
        integral=quad(lambda x:float(1/c(x)[0]),0,1,epsabs=1e-12)[0]*L
        v=VT*(2*Dm/(Dp+Dm)*np.log(right/left)+J*integral/(F*(Dp+Dm)))
    return float(v),float(left),float(right)


def film(vstep,times,N,tol):
    """Fast-electron continuum limit solved with the harmonic diffusion primitive."""
    cmax,L,Li,electron=25000.,300e-9,1e-16,1e-11
    a=1.
    d=Li*electron/(Li+electron)
    energy=lambda x:2.8-x-2*VT*np.log(x/(1-x))
    lo=brentq(lambda x:energy(x)-3,1e-12,1-1e-12)
    hi=brentq(lambda x:energy(x)-vstep,1e-12,1-1e-12)
    h=L/N
    U=lambda x:d*(-2*np.log1p(-x)+a*x*x/(2*VT))

    def ode(t,y):
        potential=U(y)
        flux=np.r_[0,np.diff(potential),2*(U(hi)-potential[-1])]
        return np.diff(flux)/h**2
    jac=diags([np.ones(N-1),np.ones(N),np.ones(N-1)],[-1,0,1],format="csc")
    sol=solve_ivp(ode,(0,max(times)),np.full(N,lo),t_eval=times,method="BDF",rtol=tol,
                  atol=tol*.001,jac_sparsity=jac)
    return sol.y.mean(axis=0),lo


def bernoulli(x):
    x=np.asarray(x)
    return np.divide(x,np.expm1(x),out=np.ones_like(x,dtype=float),where=np.abs(x)>1e-9)


def ghk_flux(z,p,c_l,c_r,u):
    return p*(bernoulli(z*u)*c_l-bernoulli(-z*u)*c_r)


def diffuse(c,z,q,epsr,T):
    v=R*T/F
    positive=np.dot(c,z>0)
    ld=np.sqrt(epsr*eps0*v/(2*F*positive))
    psi=-2*np.arcsinh(q/(4*F*positive*ld))
    return psi,c*np.exp(-z*psi),2*c*ld*np.expm1(-z*psi/2)


def resting(vmax,tol):
    c_l=np.array([145.,5.,110.,40.])
    z=np.array([1,1,-1,-1])
    T=310.15
    v=R*T/F
    pp=np.array([.04e-8,1e-8,.45e-8,0.])
    L=5e-6
    def state(par):
        c_r=np.exp(par[:4])
        q=par[4]*.01*v
        sl,cl,xl=diffuse(c_l,z,-q,74,T)
        sr,cr,xr=diffuse(c_r,z,q,74,T)
        vm=par[4]
        V_bulk=(vm+sl-sr)*v
        flow=ghk_flux(z,pp,cl,cr,vm)
        levels=np.log(c_r/c_l)+z*V_bulk/v
        affinity=50000/(R*T)+3*levels[0]-2*levels[1]
        X=(cr[0]/25.8)**3*(cl[1]/1.5)**2
        Y=X*np.exp(-affinity)
        pump=vmax*(X-Y)/(1+X+Y)
        residual=np.r_[(flow[:3]+[-3*pump,2*pump,0])/1e-7,
                       (c_r[3]+xr[3]/L-142)/100,np.dot(z,c_r)/100]
        return residual,V_bulk,pump,c_r
    answer=least_squares(lambda p:state(p)[0],np.r_[np.log([22.,130.,7.,142.]),-.075/v],
                         xtol=tol,ftol=tol,gtol=tol)
    if np.max(np.abs(answer.fun))>1e-6:
        raise RuntimeError(answer.message)
    return state(answer.x)[1:]


def ghk_cell(amplitude,times, tol):
    """Spatially lumped membrane, with GHK, finite cell inventory and diffuse layers."""
    from transient_exact import rates,conduct
    c_l=np.array([440.,20.,450.,10.])
    init=np.array([50.,400.,52.,398.])
    z=np.array([1,1,-1,-1])
    T=279.45
    v=R*T/F
    L=20e-6
    cm=.01
    r0=-.065
    E=z*v*np.log(c_l/init)
    p=np.r_[np.array([1200.,360.,3.])*(E[:3]-r0)/(F*z[:3]*ghk_flux(z[:3],1.,c_l[:3],init[:3],r0/v)),0.]
    # Conductances are positive. For flux into the cell, the ohmic current reverses.
    k=1-cm*sum(np.sqrt(85*eps0*v/(2*F*c[:2].sum()))/(85*eps0) for c in (c_l,init))
    aa,bb=rates(0.)
    y0=np.r_[init[:3],aa/(aa+bb)]
    def state(y):
        q=F*L*(y[0]+y[1]-y[2]-init[3])
        u=q/(cm/k)/v
        sr,cr,ex=diffuse(np.r_[y[:3],init[3]],z,q,85,T)
        # Two fixed-point corrections recover the bulk from the area-averaged amount.
        c_r=np.r_[y[:3],init[3]]
        for _ in range(2):
            c_r=np.r_[y[:3],init[3]]-ex/L
            sr,cr,ex=diffuse(c_r,z,q,85,T)
        sl,cl,el=diffuse(c_l,z,-q,85,T)
        return u,(u+sl-sr)*v,cl,cr
    def ode(inj):
        def rhs(t,y):
            u,V,cl,cr=state(y)
            gates=y[3:]
            factors=conduct(gates)/[120,36,.3]
            flux=ghk_flux(z[:3],p[:3]*factors,cl[:3],cr[:3],u)
            aa,bb=rates(u*v/k*1000)
            return np.r_[(flux+[0,inj/F,0])/L,1000*(aa*(1-gates)-bb*gates)]
        return rhs
    sol=[]
    for (start,end,I) in ((0,.02,0),(.02,.021,amplitude),(.021,.03,0)):
        s=solve_ivp(ode(I),(start,end),y0,method="DOP853",rtol=tol,atol=tol*.01,dense_output=True,max_step=5e-5)
        if not s.success:
            raise RuntimeError(s.message)
        y0=s.y[:,-1]
        sol.append(s)
    return np.array([state(sol[0 if t<=.02 else 1 if t<=.021 else 2].sol(t))[1] for t in times])


def silver_trace(V, D, E0, pzc, layers=True, tol=1e-10):
    """Binary supporting anion plus immobile-in-flux H+, conserved separately."""
    alpha=.26
    L=20e-6
    C=.2
    cno=11.
    g=4*F*D*cno/L
    K0=11.
    def evaluate(par,V):
        bulk,j,ul,sl,sr,m=par
        n=cno*bulk*(1+np.tanh(j)*np.array([-1.,1.]))
        K=min(n)**2*np.exp(-np.exp(m))
        H=K/n
        Ag=n-H
        local=np.array([-1.,1.])*g*bulk*np.tanh(j)
        ld=np.sqrt(78.4*eps0*VT/(2*F*n))
        s=np.array([sl,sr])
        Q=4*F*n*ld*np.sinh(s/2)
        Xn=2*n*ld*np.expm1(s/2)
        Xh=2*H*ld*np.expm1(-s/2)
        Kre=np.maximum(0.,2*ld*np.expm1(s/2))
        if not layers:
            s=Q=Xn=Xh=Kre=np.zeros(2)
        phi=VT*np.array([ul,ul+np.log(n[1]/n[0])])-pzc
        metal=np.array([0,V])
        a0=(E0+phi+VT*s-metal)/VT
        reaction=F*2.5*(np.maximum(Ag+local*Kre/(F*D),1e-10)*np.exp(-s)/1000*np.exp(alpha*a0)-np.exp(-(1-alpha)*a0))
        delta=n[1]-n[0]
        hmean=K*np.log(n[1]/n[0])/delta if abs(delta)>1e-6 else K/np.mean(n)
        stern=(metal-pzc-phi-VT*s-Q/C)/VT if layers else par[3:5]
        res=np.r_[(np.mean(n)+np.sum(Xn)/L)/cno-1,hmean+np.sum(Xh)/L-1,stern,(reaction+local)/g]
        return res,local[1]
    seed=[1,0.,0.,0.,0.,np.log(np.log(11.))]
    for z in np.linspace(0,V,1+max(1,int(abs(V)/.0025))):
        r=least_squares(lambda a:evaluate(a,z)[0],seed,xtol=tol,ftol=tol,gtol=tol,
                        x_scale="jac",bounds=([.9,-4,-12,-5,-5,-12],[1.1,4,12,5,5,5]))
        if np.max(np.abs(r.fun))>2e-6:
            raise RuntimeError((z,r.fun.tolist()))
        seed=r.x
    return evaluate(seed,V)[1]
