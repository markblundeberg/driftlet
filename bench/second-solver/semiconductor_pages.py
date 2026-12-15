"""Re-solve the template voltages in Python. JS contributes only inputs and readouts."""
import json
import sys
from pathlib import Path

from collocate import continuum
from semiconductor import dember

raw_dir,out_dir=map(Path,sys.argv[1:3])
out_dir.mkdir(parents=True,exist_ok=True)

for name in sys.argv[3:] or ("dark","schottky","dember","solar"):
    case=json.loads((raw_dir/(name+".json")).read_text())
    ref=[]
    def add(i,r,term,field,val,note,scale=1):
        row=r["terminals"][term]
        label,unit={"V":("open-circuit terminal voltage","V"),"current":("terminal current","A/m²")}[field]
        ref.append(dict(index=i,point=note,reading=label,unit=unit,expected=val*scale,
                        actual=row[field]*scale,method="independent drift–diffusion collocation",scope=term))
    if name in ("dark","schottky"):
        term="right" if name=="dark" else "left"
        pv=[r["terminals"][term]["V"] for r in case["rows"] if r["ok"] and r["terminals"][term]["V"]>0]
        refs=continuum(name,1e-6,lengths_input=[2.,2.] if name=="dark" else None,
                        no_srh=name=="dark",targets=[round(v,6) for v in pv])
        for i,r in enumerate(case["rows"]):
            v=r["terminals"][term]["V"]
            if v>0:add(i,r,term,"current",refs[str(round(v,6))]["current"],f"{v:g} V")
    if name=="dember":
        for i,r in enumerate(case["rows"]):
            suns=r["drive"].get("light",0)
            if suns:
                answer=dember(1e-8,suns)
                add(i,r,"right","V",answer["V"],f"light ×{suns:g}")
    if name=="solar":
        # Assign the documented case by its physical thickness and most recent explicit light drive.
        current_light={}
        groups={}
        for i,r in enumerate(case["rows"]):
            if r["verb"]!="solve" or not r.get("ok"):continue
            light=r["drive"].get("light",current_light.get(r["id"],1.))
            current_light[r["id"]]=light
            thickness=case["definitions"][r["id"]]["regions"][1]["length"]*1e6
            groups.setdefault((thickness,light),[]).append((i,r))
        for (thickness,light),items in groups.items():
            on=[(i,r) for i,r in items if r["drive"].get("V",{}).get("right",0)>0.]
            if len(on)>5:
                on=[on[k] for k in (3,7,11,15,19) if k<len(on)]
            vv=[r["terminals"]["right"]["V"] for i,r in on]
            sols=continuum("solar",2e-6,lengths_input=[1.,thickness],brightness=light,targets=vv)
            for i,r in items:
                stem=f"{light:g} sun, {thickness:g} µm"
                if r["drive"].get("I"):
                    add(i,r,"right","V",sols["oc"]["V"],stem+" at open circuit")
                elif not r["terminals"]["right"]["V"]:
                    add(i,r,"right","current",sols["sc"]["current"],stem+" at short circuit")
            for i,r in on:
                u=r["terminals"]["right"]["V"]
                p=min((k for k in sols if k not in ("sc","oc")),key=lambda v:abs(float(v)-u))
                add(i,r,"right","current",sols[p]["current"],stem+f" at {u:.5g} V")
    (out_dir/(name+".json")).write_text(json.dumps(ref))
    print(name,len(ref),flush=True)
