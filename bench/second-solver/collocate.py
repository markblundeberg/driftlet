"""Poisson and drift diffusion in dimensionless Slotboom (integrating-factor) variables."""
import json
import sys

import numpy as np
from scipy.integrate import solve_bvp, simpson

from semiconductor import F, Dn, Dp, ni, vt, phi_i, poisson, micron, density, contacts, light_rate, initial_grid, n0


def continuum(kind,tol,*,lengths_input=None,brightness=1.,targets=None,no_srh=False):
    solar=kind=="solar"
    barrier=kind=="schottky"
    lengths=np.array([2.] if barrier else [1.,100. if solar else 1.])
    if lengths_input is not None:
        lengths=np.array(lengths_input)
    dop=np.array([density(1e16)] if barrier else [density(1e18 if solar else 1e17),-density(1e16)])
    ends=contacts(dop)
    if barrier:
        u_wall=(-0.85-phi_i)/vt
        n_eq=ni*np.exp(u_wall)
        p_eq=ni*np.exp(-u_wall)
        speed=1.12e6*300**2/(F*n0)
    tau=np.inf if no_srh else (1e-5 if solar else 1e-7)
    j0=1e-3 if solar else 1e-4
    nreg=len(lengths)
    offset=np.r_[0,np.cumsum(lengths)[:-1]]
    grid=initial_grid()
    seed=np.zeros((6*nreg,grid.size))
    seed[2::6]=1
    seed[3::6]=1
    if barrier:
        seed[0]=ends[0]+(u_wall-ends[0])*np.exp(-10*grid)
    else:
        mid=np.mean(ends)
        seed[0]=ends[0]+(mid-ends[0])*np.exp(12*(grid-1))
        seed[6]=ends[1]+(mid-ends[1])*np.exp(-12*lengths[1]*grid)
    scale_n=scale_p=1.
    current_rows={}

    def run(v,sun,old,old_scales,goal,open_circuit=False):
        # Rescale the integrating factors as the voltage or illumination is raised.
        sn=max(1.,sun*2e7)
        sp=max(1.,sun*2e7,np.exp(v/vt))
        mesh,y=old
        y=y.copy()
        y[2::6]*=old_scales[0]/sn
        y[3::6]*=old_scales[1]/sp

        def coefficients(t,y,jac=False):
            result=np.zeros((len(y),len(y),len(t))) if jac else np.empty_like(y)
            for k,(u,field,a,b,jn,jp) in enumerate(y.reshape(nreg,6,-1)):
                d=k*6
                nstar=sn*ni*np.exp(np.clip(u,-95,95))
                pstar=sp*ni*np.exp(np.clip(-u,-95,95))
                n,p=nstar*a,pstar*b
                drive_n=-micron*j0/(Dn*nstar)
                drive_p=-micron*j0/(Dp*pstar)
                if not barrier:
                    norm=np.maximum(n+p+2*ni,2*ni)
                    pair=n*p-ni**2
                    rec=pair/(tau*norm)
                    S=(sun*light_rate(offset[k]+lengths[k]*t)-rec)*micron/j0 if solar else -rec*micron/j0
                else:
                    S=0*t
                if not jac:
                    result[d:d+6]=lengths[k]*np.array([field,poisson*(n-p-dop[k]),
                                                      drive_n*jn,drive_p*jp,S,S])
                    continue
                block=result[d:d+6,d:d+6]
                block[0,1]=1
                block[1,0]=poisson*(n+p)
                block[1,2]=poisson*nstar
                block[1,3]=-poisson*pstar
                block[2,0]=-drive_n*jn
                block[2,4]=drive_n
                block[3,0]=drive_p*jp
                block[3,5]=drive_p
                if not barrier:
                    dr_dn=(p-pair/norm)/(tau*norm)
                    dr_dp=(n-pair/norm)/(tau*norm)
                    block[4:,0]=-micron/j0*(dr_dn*n-dr_dp*p)
                    block[4:,2]=-micron/j0*dr_dn*nstar
                    block[4:,3]=-micron/j0*dr_dp*pstar
                block*=lengths[k]
            return result

        def boundary(a,b,V):
            w=V/vt
            if barrier:
                # Multiply each kinetic row by a scaling that keeps all entries near unity.
                cn=speed*n_eq/j0
                cp=speed*p_eq/j0
                return np.r_[a[0]-u_wall-w,b[[0,2,3]]-[ends[0],1/sn,1/sp],
                     (a[4]+cn*(np.exp(w)*sn*a[2]-1))/(1+cn*np.exp(w)*sn),
                     (a[5]+cp*(np.exp(-w)*sp*a[3]-1))/(1+cp*np.exp(-w)*sp)]
            return np.r_[a[[0,2,3]]-[ends[0],1/sn,1/sp],
                         b[[6,8,9]]-[ends[1]+w,np.exp(-w)/sn,np.exp(w)/sp],
                         b[:6]-a[6:]]

        if open_circuit:
            sol=solve_bvp(lambda t,y,p:coefficients(t,y),lambda a,b,p:np.r_[boundary(a,b,p[0]),b[10]-b[11]],
                mesh,y,p=[v],tol=goal,bc_tol=1e-10,max_nodes=28000,
                fun_jac=lambda t,y,p:(coefficients(t,y,True),np.zeros((12,1,len(t)))))
        else:
            sol=solve_bvp(coefficients,lambda a,b:boundary(a,b,v),mesh,y,tol=goal,
                bc_tol=1e-10,max_nodes=28000,fun_jac=lambda t,y:coefficients(t,y,True))
        if not sol.success:
            raise RuntimeError((kind,v,sun,goal,sol.message,sol.x.size,np.max(sol.rms_residuals)))
        return sol,(sn,sp)

    def add(label,sol,scales,v,sun):
        ps=[]
        t=np.linspace(0,1,501)
        sn,sp=scales
        ns=[]
        for k,(u,field,a,b,jn,jp) in enumerate(sol.sol(t).reshape(nreg,6,-1)):
            n=sn*ni*np.exp(u)*a
            p=sp*ni*np.exp(-u)*b
            if min(n.min(),p.min())<=0:
                raise RuntimeError(("nonpositive density",kind,v,k,n.min(),p.min()))
            x=(offset[k]+lengths[k]*t)*micron
            ps.append({"x":x.tolist(),"phi":(phi_i+vt*u).tolist(),"e-":n.tolist(),"h+":p.tolist()})
            if not barrier:
                nt=ni**2
                # Direct carrier continuity integral, evaluated independently on dense points.
                t2=np.linspace(0,1,25001)
                u2,_,a2,b2,j2,_=sol.sol(t2).reshape(nreg,6,-1)[k]
                n2,p2=sn*ni*np.exp(u2)*a2,sp*ni*np.exp(-u2)*b2
                src=sun*light_rate(offset[k]+lengths[k]*t2)-(n2*p2-nt)/(tau*(n2+p2+2*ni))
                ns.append(float(simpson(src,x=lengths[k]*t2*micron)-j0*(j2[-1]-j2[0])))
        J=F*j0*((sol.y[5,0]-sol.y[4,0]) if barrier else (sol.y[10,-1]-sol.y[11,-1]))
        current_rows[label]={"current":float(J),"V":float(v),"nodes":len(sol.x),
                 "residual":float(np.max(sol.rms_residuals)),"fluxBalance":ns,"profiles":ps}

    def step(V,sun,s,sc,goal=None,op=False):
        if goal is None:
            goal=max(tol,1e-5)
        return run(V,sun,(s.x,s.y),sc,goal,op)

    s,sc=run(0,0,(grid,seed),(1,1),1e-5)
    if solar:
        for suns in np.r_[np.geomspace(1e-8,0.5*brightness,43),brightness]:
            s,sc=step(0,suns,s,sc)
        s,sc=step(0,brightness,s,sc,tol)
        add("sc",s,sc,0,brightness)
        start=0.55 if brightness==1. else 0.49
        targets=sorted(set(targets or ()))
        points=np.r_[np.arange(.01,start,.01),start,targets]
        # The otherwise duplicate coordinates are removed by rounding the continuation steps.
        points=sorted(set(round(float(x),12) for x in points if x>0))
        for V in points:
            s,sc=step(V,brightness,s,sc)
            if any(abs(V-x)<1e-10 for x in targets):
                ss,ssc=step(V,brightness,s,sc,tol)
                add(str(V),ss,ssc,V,brightness)
        s,sc=step(V,brightness,s,sc,tol,True)
        add("oc",s,sc,s.p[0],brightness)
    else:
        samples=targets or ((0.1,0.2,0.3) if barrier else (0.1,0.3,0.5))
        for i in range(1,round(max(samples)*200)+1):
            V=i/200
            s,sc=step(V,0,s,sc)
            if V in samples:
                s,sc=step(V,0,s,sc,tol)
                add(str(V),s,sc,V,0)
    return current_rows


if __name__=="__main__":
    name,text=sys.argv[1:]
    rows=continuum(name,float(text))
    with open(f"py-{name}-{text}.json","w") as file:
        json.dump(rows,file)
    print(name,text,{k:(v["current"],v["V"],v["nodes"]) for k,v in rows.items()})
