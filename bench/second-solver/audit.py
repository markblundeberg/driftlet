"""Compare page readings with independent references and retain the displayed status."""
import argparse
import json
import sys
from pathlib import Path

import numpy as np

from semiconductor import F,R,eps0
from steady_exact import membrane,mos,supported,tft,unsupported,data
from transient_exact import cap as cap_reference, capFull, battery, rates, conduct, axon
from references import (VT, scld, lamp, pb_semiconductor, debye_salt_junction, gcs,
                        electrolyte, film, ghk_cell, resting, silver_trace)
from voltammetry import diffusion_kernel,Triangle
from mos_fermi import check as mos_statistics

rows=[]
missed=[]
FLOAT_CHANGED=1e-10


def terminal(row, name, field="current"):
    return row["terminals"][name][field]


def difference(a,b):
    return None if abs(a)<FLOAT_CHANGED else (b-a)*100/abs(a)


def save(raw,row,point,observable,unit,expected,actual,method,matched=True,scope=""):
    """Warnings about unrelated quantities are retained without being attributed to a reading."""
    if expected is None or not np.isfinite(expected) or not np.isfinite(actual):
        return
    percent=difference(expected,actual)
    warnings=row.get("warnings") or []
    status=row.get("status") or ""
    alert=[w.get("code") for w in warnings if w.get("code") and w["code"] in status]
    rows.append(dict(case=raw["name"],reading=observable,point=point,unit=unit,
        python=float(expected),driftlet=float(actual),errorPercent=percent,absoluteError=float(actual-expected),
        method=method,matched=matched,nodes=len(row.get("x",[])),scope=scope,
        warnings=warnings,statusLine=status,visibleCodes=alert,
        readingWarnings=[w.get("code") for w in warnings if w.get("reading")==scope+(
          " V" if unit in ("V","mV") else " charge" if unit=="C/m²" else " current")]))


def readings(raw):
    name=raw["name"]
    out=[r for r in raw["rows"] if r.get("ok") is not False]
    steady=[r for r in out if r["verb"]=="solve"]
    runs=[r for r in out if r["verb"]=="advance"]
    imp=[r for r in out if r["verb"]=="impedance"]
    defs=raw["definitions"]

    def write(r,point,label,unit,a,b,method,matched=True,scope=""):
        save(raw,r,point,label,unit,a,b,method,matched,scope)

    if name in ("dark","schottky","solar","dember","led","pec","corrosion"):
        path=REFERENCE_CACHE/(name+".json")
        if not path.exists():
            missed.append({"case":name,"reason":"continuum BVP output unavailable"})
            return
        for item in json.loads(path.read_text()):
            r=raw["rows"][item["index"]]
            write(r,item["point"],item["reading"],item["unit"],item["expected"],item["actual"],
                  item["method"],item.get("matched",True),item.get("scope",""))
        return

    if name in ("membrane", "tft","supported"):
        table={"membrane":membrane,"tft":tft,"supported":supported}[name](1e-10)
        for r in steady:
            term="right" if name=="tft" else "left"
            V=terminal(r,term,"V")
            if name=="tft":
                if V==0: continue
                p=table[f"{V:g}"]
                write(r,f"{V:g} V drain","drain current","µA",1e6*p["current"],terminal(r,term)*2e-6,
                      "charge sheet and Lambert W",scope="right")
            elif name=="membrane":
                if r["drive"].get("I"):
                    write(r,"open circuit","left voltage","mV",1e3*table["rest"]["V"],1e3*V,"Donnan/EN collocation",scope="left")
                    continue
                k=f"{V:.8g}"
                if k not in table: continue
                p=table[k]
                i=r["region"].index(1)-1
                write(r,f"{V:g} V","left current","A/m²",p["current"],terminal(r,term),"Donnan/EN collocation",scope="left")
                write(r,f"{V:g} V","dilute-face Na⁺","mol/m³",p["faceC"],r["c"]["Na+"][i],"neutral water flux balance",scope="local")
            else:
                eta=round(V-table["rest"]["V"],7)
                if r["drive"].get("I"):
                    write(r,"open circuit","electrode voltage","V",table["rest"]["V"],V,"Nernst and Ag/AgCl ladder",scope="left")
                elif str(eta) in table:
                    write(r,f"{eta:g} V above rest","anodic current","A/m²",table[str(eta)]["current"],
                          terminal(r,term),"EN Nernst–Planck shooting",scope="left")
        if name=="supported" and runs:
            for r in runs[:1]:
                t=np.array(r["trace"]["t"])
                V=terminal(r,"left","V")
                I=np.array(r["trace"]["terminals"]["left"]["current"])
                for j in range(1,len(t)):
                    pure=F*10*np.sqrt(data["IONS"]["Fe2+"]["D"]/(np.pi*t[j]))
                    write(r,f"{t[j]*1e3:g} ms","oxidation current","A/m²",pure,I[j],"Cottrell short-time limit",False,"left")
        return

    if name=="junction":
        for r in steady:
            H=r["c"]["H+"]
            stats=bool(r["id"]%2)
            expected=debye_salt_junction(H[0],H[-1],stats,data["IONS"]["H+"]["D"],data["IONS"]["Cl-"]["D"])
            write(r,f"{H[-1]/H[0]:.3g}:1 {'Debye–Hückel' if stats else 'ideal'}","Cl⁻ cell voltage","mV",
                  1e3*expected,1e3*terminal(r,"right","V"),"binary Nernst–Planck first integral",scope="right")
        return

    if name=="agbare":
        L=100e-6
        D=data["IONS"]["Ag+"]["D"]
        for r in steady:
            v=terminal(r,"right","V")
            if v==0:continue
            p=4*F*D*10/L*np.tanh(v/(4*VT))
            write(r,f"{v:g} V","right current","A/m²",p,terminal(r,"right"),"conserved blocked anion, exact",scope="right")
        return

    if name=="ag":
        D=data["IONS"]["Ag+"]["D"]
        E=data["IONS"]["Ag+"]["mu0"]/F
        pzc=E+VT*np.log(.01)
        for r in steady:
            v=terminal(r,"right","V")
            if v==0:continue
            expected=silver_trace(v,D,E,pzc)
            write(r,f"{v:g} V","right current","A/m²",expected,terminal(r,"right"),
                  "binary diffuse layers with separately conserved trace H⁺",scope="right")
        return

    if name in ("mos","mott","double"):
        for r in imp:
            if r.get("Z") is None or r.get("from") is None:
                continue
            base=raw["rows"][r["from"]]
            definition=defs[base["id"]]
            term="right" if name=="mos" else "left"
            V=terminal(base,term,"V")
            Z=r["Z"]["im"][0]; f=r["f"][0]
            actual=-1/(2*np.pi*f*Z)
            materials=definition["materials"]
            if name=="double":
                eps=78.4
                c=10.
                aq=materials["water"]
                mu=aq["species"]["Cl-"]["mu0"]
                pzc=mu/F+VT*np.log(c/1000)
                expected=gcs(V-pzc,c,.2,eps)[1]
            elif name=="mott":
                si=materials["Si"]
                expected=pb_semiconductor(V,definition["T"],si,definition["regions"][0]["donors"],
                                           0,eps_water=78.4*eps0,salt=100,alignment=.39)[0]
            else:
                si=materials["Si"]
                expected=pb_semiconductor(V,definition["T"],si,-definition["regions"][0]["acceptors"],
                    .05,c_series=1/(1/10+1/(3.9*eps0/1e-8)))[0]
            write(base,f"{V:.6g} V, {f:g} Hz","series capacitance","F/m²",expected,actual,
                  "Poisson–Boltzmann charge derivative", True,term)
        return

    if name=="sclid":
        for trap in (True,):
            states=[r for r in steady if bool(defs[r["id"]].get("bulkReactions"))==trap and terminal(r,"left","V")>0]
            br=[terminal(r,"left","V") for r in states]
            if not br: continue
            coarse=scld(br,trap,1.5e-4 if not trap else 3e-5)
            fine=scld(br,trap,7e-5 if not trap else 8e-6)
            for r,v in zip(states,br):
                val,n=fine[v]
                write(r,f"{v:g} V, {'equilibrated traps' if trap else 'fixed half-fill'}",
                      "left current","A/m²",val,terminal(r,"left"),f"Poisson/log-hole BVP {n:g} knots, Δ={abs(coarse[v][0]-val):.2g}",scope="left")
        return

    if name=="lamp":
        for r in runs:
            if r.get("from") is None or r.get("trace") is None: continue
            start=raw["rows"][r["from"]]
            light=start["drive"].get("light",1)
            t=np.array(r["trace"]["t"])
            ref=lamp(light,t-t[0])
            vv=r["trace"]["terminals"]["right"]["V"]
            for t_req in (0,1e-5,4e-5,1e-4,1.6e-4):
                k=np.argmin(abs(t-t[0]-t_req))
                write(r,f"{t_req*1e6:g} µs, lamp ×{light:g}","open-circuit voltage","V",
                      ref[k],vv[k],"uniform SRH–Auger scalar ODE",scope="right")
        return

    if name.startswith("electrolyte"):
        for r in steady+runs:
            J=terminal(r,"right")
            if J<1e-9:continue
            length=defs[r["id"]]["regions"][0]["length"]
            cap=4*F*1000*4e-11/length
            if r["verb"]=="solve":
                if J>=cap: continue
                v,c1,c2=electrolyte(J,length)
                period="steady"
            else:
                prior=0.; t=r["time"]
                if r.get("from") is not None:
                    prev=raw["rows"][r["from"]]
                    t-=prev.get("time",0)
                    if length==300e-6:
                        prior=30/(2*F*4e-11)/3
                    elif np.isclose(J,300):
                        # The 0.1 s frames share one current step.
                        t=r["time"]
                v,c1,c2=electrolyte(J,length,t,prior)
                period=f"{t:g} s"
            if v is None:continue
            point=f"{J:g} A/m², {length*1e6:g} µm, {period}"
            write(r,point,"terminal voltage","mV",1e3*v,1e3*(terminal(r,"right","V")-terminal(r,"left","V")),
                  "binary EN diffusion eigenmodes",scope="right")
            write(r,point,"depleted-end Li⁺","mol/m³",c1,r["c"]["Li+"][0],
                  "binary EN diffusion eigenmodes",scope="local")
        return

    if name=="film":
        if not runs: return
        ts=[r["time"] for r in runs if r["time"]<=100]
        if not ts:return
        values,lo=film(2.4,ts,320,1e-8)
        check,_=film(2.4,ts,160,2e-8)
        left_q=0
        for r,a,b in zip(runs,values,check):
            trace=r.get("trace")
            if not trace:continue
            left_q-=trace["total"]["left"]
            fill=lo+left_q/(F*25000*300e-9)
            write(r,f"{r['time']:g} s","site filling","fraction",a,fill,f"fast-electron diffusion, 320 cells, Δ={abs(a-b):.2g}",True,"left")
            trans=lambda x:.8*10**(-.004*(x-lo)*F*25000*300e-9)
            write(r,f"{r['time']:g} s","optical transmission","fraction",trans(a),trans(fill),
                "fast-electron diffusion and passed charge",True,"left")
        return

    if name.startswith("resting"):
        vm={"resting":1.4e-7,"resting-low":.9e-7,"resting-high":2e-7}[name]
        ref,pump,c=resting(vm,1e-12)
        for r in steady:
            v=r["phi"][-1]-r["phi"][0]
            write(r,f"{vm:g} mol/(m²·s) pump","resting potential","mV",1e3*ref,1e3*v,
                "GHK/pump, PN charge, sealed A⁻ inventory",scope="bulk")
            write(r,f"{vm:g} mol/(m²·s) pump","intracellular Na⁺","mol/m³",c[0],r["c"]["Na+"][-1],
                "GHK/pump, PN charge, sealed A⁻ inventory",scope="bulk")
        return

    if name=="capacitor":
        def full(amp,L):
            c=100.
            for _ in range(8):
                q,C=gcs(amp/2,c,.2,78.4)
                cd=np.sqrt(2*78.4*eps0*F*c/VT)
                s=2*np.arcsinh(q/(2*VT*cd))
                ld=78.4*eps0/cd
                c=100-8*c*ld*(np.cosh(s/2)-1)/L
            return q
        for r in steady:
            amp=2*terminal(r,"right","V")
            if amp<=0.:continue
            length=defs[r["id"]]["regions"][0]["length"]
            write(r,f"{amp:g} V, 1 mm","right charge","C/m²",full(amp,length),terminal(r,"right","charge"),
                  "nonlinear Gouy–Chapman–Stern and conserved salt",scope="right")
        p=cap_reference(25)
        for r in runs:
            if not r["trace"]:continue
            amp=2*terminal(r,"right","V")
            tt=r["trace"]["t"]
            qq=r["trace"]["terminals"]["right"]["passed"]
            ii=r["trace"]["terminals"]["right"]["current"]
            for k,t in enumerate(tt):
                if t<=0:continue
                expected=min(p,key=lambda s:abs(float(s)-t))
                if abs(float(expected)-t)>1e-12:continue
                state=p[expected]
                point=f"{amp*1e6:g} µV at {t*1e9:g} ns, {len(r['x'])} nodes"
                write(r,point,"right passed charge","C/m²",state["charge"]*amp/.0001,qq[k],
                      "linear Debye–Falkenhagen transform",scope="right")
                write(r,point,"right current","A/m²",state["current"]*amp/.0001,ii[k],
                      "linear Debye–Falkenhagen transform",scope="right")
        return

    if name=="clamp":
        from scipy.optimize import minimize_scalar
        E=R*279.45/F*np.log(440/50)
        a0,b0=rates(-65.)
        g0=a0/(a0+b0)
        for r in runs:
            V=terminal(r,"right","V")
            a,b=rates(V*1000)
            ginf=a/(a+b)
            trace=r["trace"]
            fun=lambda tau:conduct(ginf+(g0-ginf)*np.exp(-(a+b)*tau))[0]*(V-E)*10
            peak=minimize_scalar(fun,bounds=(0,5),method="bounded")
            actual=-F*np.max(trace["probes"][0])
            write(r,f"{V*1e3:g} mV clamp","peak outward Na⁺ current","A/m²",peak.fun,actual,
                  "point HH exact gate exponentials; finite baths in template",False,"Na+")
        return

    if name=="ghk":
        for r in runs:
            tr=r["trace"]
            if not tr:continue
            t=np.asarray(tr["t"])
            v=np.asarray(tr["probes"][0])
            spec=r["drive"].get("I",{}).get("pipette",{})
            amp=max(spec.get("values",[.1])) if isinstance(spec,dict) else .1
            ref=ghk_cell(amp,t,1e-8)
            k=np.argmin(abs(t-.01995))
            write(r,f"{amp:g} A/m² pulse","voltage before pulse","mV",1e3*ref[k],1e3*v[k],
                  "lumped GHK with inventory and diffuse layers",False,"bulk")
            write(r,f"{amp:g} A/m² pulse","peak voltage after pulse","mV",
                  1e3*max(ref[t>=.02]),1e3*max(v[t>=.02]),"lumped GHK with inventory and diffuse layers",False,"bulk")
        return

    if name=="axon":
        p=axon(.25)
        for r in runs:
            tr=r.get("trace")
            if not tr or len(tr["probes"])!=2: continue
            t=tr["t"]
            crossings=[]
            for v in tr["probes"]:
                k=np.flatnonzero(np.asarray(v)>0)[0]
                crossings.append(np.interp(0,v[k-1:k+1],t[k-1:k+1]))
            write(r,f"{len(r['x'])} nodes","pulse speed","m/s",p["speed"],.02/(crossings[1]-crossings[0]),
                  "independent HH cable; finite PNP baths change ion composition",True,"profile")
        return

    if name=="battery":
        b=battery(2048,1e-8)
        local=REFERENCE_CACHE/"particle.json"
        fem=json.loads(local.read_text()) if local.exists() else None
        for r in runs:
            t=r["time"]
            j=-terminal(r,"right")
            nominal=F*63104*(4/3)*np.pi*(5.22e-6)**3*.9/3600
            C=min([.2,1,5],key=lambda c:abs(j/nominal-c))
            ref=(fem or b)[f"{C:g}"]
            if r.get("stopped"):
                write(r,f"{C:g}C","3.7 V cutoff","s",ref["cut"]["t"],t,"local kinetics FEM" if fem else "sphere modes, uniform reaction",bool(fem),"right")
            elif abs(t-1800/C)<1e-6:
                write(r,f"{C:g}C at {t:g} s","collector voltage","V",ref[f"{t:g}"]["V"],terminal(r,"right","V"),
                    "local kinetics FEM" if fem else "sphere modes, uniform reaction",True,"right")
        return

    if name.startswith("cv"):
        for r in runs:
            defn=defs[r["id"]]
            tr=r["trace"]
            I=np.array(tr["terminals"]["left"]["current"])
            ts=np.array(tr["t"])
            v=np.array(tr["terminals"]["left"]["V"])
            jd=defn["interfaces"]["Pt|layer"]["reactions"][0]["k0"]
            p=Triangle(v[0],v.max(),.5 if name.endswith("fast") else .1)
            salt=defn["regions"][1]["c0"]
            order=["H+","Cl-","Fe3+","Fe2+"]
            D=[data["IONS"][k]["D"] for k in order]
            mu=[data["IONS"][k]["mu0"] for k in order]
            y=diffusion_kernel(298.15,[salt[k] for k in order],D,mu,data["AgAgCl"]["offset"],
                defn["regions"][1]["length"],jd,p,ts,.003)
            write(r,f"{p.scan:g} V/s, k₀={jd:g}","anodic peak","A/m²",max(y),max(I),
                  "planar diffusion kernel with series resistance; no migration",False,"left")
            write(r,f"{p.scan:g} V/s, k₀={jd:g}","peak separation","mV",1e3*(v[y.argmax()]-v[y.argmin()]),
                  1e3*(v[I.argmax()]-v[I.argmin()]),"planar diffusion kernel with series resistance; no migration",False,"left")
        return

    missed.append({"case":name,"reason":"no independent bulk reference in this run"})


def main(argv):
    global REFERENCE_CACHE
    p=argparse.ArgumentParser()
    p.add_argument("raw",type=Path)
    p.add_argument("out",type=Path)
    p.add_argument("--reference-cache",type=Path,default=Path("."))
    args=p.parse_args(argv)
    REFERENCE_CACHE=args.reference_cache
    failures=[]
    for file in sorted(args.raw.glob("*.json")):
        raw=json.loads(file.read_text())
        if raw.get("thrown"):
            failures.append({"case":raw["name"],"thrown":raw["thrown"]})
        failures.extend({"case":raw["name"],"drive":r.get("drive"),"statusLine":r.get("status"),
                         "warnings":r.get("warnings"),"reason":r.get("reason")}
                        for r in raw["rows"] if r.get("ok") is False)
        before=len(rows)
        try:
            readings(raw)
        except (RuntimeError,ValueError,IndexError,KeyError,TypeError) as exc:
            missed.append({"case":raw["name"],"reason":str(exc)})
        if len(rows)==before and not any(m["case"]==raw["name"] for m in missed):
            missed.append({"case":raw["name"],"reason":"no comparable successful results"})
        print(raw["name"],len(rows)-before,flush=True)
        args.out.write_text(json.dumps(dict(rows=sorted(rows,key=lambda r:-abs(r["errorPercent"] or 0)),notCompared=missed,failedResults=failures),indent=2,allow_nan=False)+"\n")
    rows.sort(key=lambda r:-abs(r["errorPercent"] or 0))
    controls={}
    mos_path=args.raw/"mos.json"
    if mos_path.exists():
        controls["fermiMOS"]=mos_statistics(json.loads(mos_path.read_text()))
    args.out.write_text(json.dumps(dict(rows=rows,notCompared=missed,failedResults=failures,modelControls=controls),
                                  indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main(sys.argv[1:])
