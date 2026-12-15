"""Full illuminated electrode where it converges, and two labeled model comparisons."""
import json
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

from semiconductor import F,R
from photoelectrode import sweep
from references import boltzmann

raw,out=map(Path,sys.argv[1:3])
out.mkdir(exist_ok=True)

for name in sys.argv[3:] or ["led","pec","corrosion"]:
    case=json.loads((raw/(name+".json")).read_text())
    rows=case["rows"]
    refs=[]
    def add(i,point,reading,unit,expected,actual,method,matched=False,scope=""):
        refs.append(dict(index=i,point=point,reading=reading,unit=unit,expected=float(expected),
                         actual=float(actual),method=method,matched=matched,scope=scope))
    if name=="led":
        for i,r in enumerate(rows):
            if not r.get("ok"):continue
            d=case["definitions"][r["id"]]
            Eg=d["materials"]["layer"]["species"]["h+"]["mu0"]/F
            thickness=d["regions"][1]["length"]
            J=r["terminals"]["right"]["current"]
            v=r["terminals"]["right"]["V"]
            B=d["bulkReactions"][0]["kf"]["layer"]
            trap=d["bulkReactions"][1]["srh"]["layer"]
            cn=d["bulkReactions"][2]["auger"]["layer"]
            A=1/(trap["tauN"]+trap["tauP"])
            C=cn["Cn"]+cn["Cp"]
            N=brentq(lambda n:A*n+B*n*n+C*n**3-J/(F*thickness),0,1e5)
            add(i,f"{Eg:g} eV, {J:.5g} A/m²","internal radiative efficiency","fraction",
                B*N*N*F*thickness/J,F*r["reactions"][0]/J,"uniform equal-carrier ABC limit",False,"recombination")
    elif name=="pec":
        for k,d in enumerate(case["definitions"]):
            selected=[(i,r) for i,r in enumerate(rows) if r["id"]==k and r.get("ok")]
            # A dark solve and a lit solve are followed by interleaved lit and dark voltages.
            if not selected:continue
            lit=selected[2::2]
            vv=[r["terminals"]["right"]["V"] for i,r in lit]
            try:
                prediction=sweep(d,vv,True)
            except RuntimeError as exc:
                print(f"PEC #{k}: {exc}",flush=True)
                prediction={}
            if prediction:
                i,r=selected[1]
                add(i,f"surface {k+1}","open-circuit voltage","V",prediction["oc"],
                    r["terminals"]["right"]["V"],"PNP/electroneutral acid collocation",True,"right")
                for i,r in lit:
                    v=r["terminals"]["right"]["V"]
                    add(i,f"surface {k+1}, {v:g} V","illuminated current","A/m²",
                        prediction[round(v,12)],r["terminals"]["right"]["current"],
                        "PNP/electroneutral acid collocation",True,"right")
            else:
                T=d["T"]
                v=R*T/F
                si=d["materials"]["Si"]
                ni,e,h=boltzmann(si,T)
                R0=d["interfaces"]["acid|Si"]["reactions"][1]["k0"]
                na=d["regions"][1]["acceptors"]
                S=R0*na/(e["cRef"]*h["cRef"])
                L=d["regions"][1]["length"]
                Ln=np.sqrt(e["D"]*1e-5)
                j0=F*ni*ni/na*(S+e["D"]/Ln/np.tanh(L/Ln))
                G=lambda x:sum(l["flux"]*l["alpha"]*np.exp(-l["alpha"]*x) for l in d["light"].values())
                coll=F*quad(lambda x:G(x)*np.sinh((L-x)/Ln)/np.sinh(L/Ln),0,L,epsabs=1e-13)[0]
                i,r=selected[1]
                add(i,f"surface {k+1}","open-circuit voltage","V",v*np.log1p(coll/j0),
                    r["terminals"]["right"]["V"],"low-injection diffusion/surface recombination limit",False,"right")
                i,r=lit[-1]
                add(i,f"surface {k+1}, 0 V","illuminated current","A/m²",-coll,
                    r["terminals"]["right"]["current"],"ideal short-circuit minority diffusion",False,"right")
    else:
        # At the advance endpoint the only path is internal, so the sum of terminal charge
        # currents must vanish. This is a conservation check, not a transport reference.
        for i,r in enumerate(rows):
            if not r.get("ok"):continue
            currents=[r["terminals"][n]["current"] for n in r["terminals"]]
            scale=sum(abs(v) for v in currents)
            if scale:
                add(i,f"{r['time']:g} s","net current / absolute ring currents","fraction",0,
                    sum(currents)/scale,"isolated-drop charge conservation",False,"all rings")
    (out/(name+".json")).write_text(json.dumps(refs))
    print(name,len(refs),flush=True)
