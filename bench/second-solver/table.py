"""Render the short, curated audit table from results.json."""
import json
from pathlib import Path
import sys

SELECTED = [
    ("Donnan membrane", "membrane", "dilute-face Na⁺", "1 V"),
    ("Electrolyte near Sand depletion", "electrolyte", "depleted-end Li⁺", "9.7 s"),
    ("Blocking plates, charge relaxation", "capacitor", "right current", "100 µV at 1000 ns, 55 nodes"),
    ("Blocking plates, equilibrium", "capacitor", "right charge", "0.2 V, 1 mm"),
    ("Battery electrolyte, near Sand depletion", "electrolyte", "terminal voltage", "9.7 s"),
    ("Battery electrolyte, held current", "electrolyte", "terminal voltage", "154 A/m²"),
    ("Squid axon, coarse template grid", "axon", "pulse speed", "36 nodes"),
    ("Trapped hole diode", "sclid", "left current", "10 V"),
    ("Electrochromic film", "film", "site filling", "5 s"),
    ("MOS in inversion", "mos", "series capacitance", "2 V, 1000 Hz"),
    ("Solar junction", "solar", "open-circuit terminal voltage", "at open circuit"),
    ("Cell membrane with pump", "resting", "resting potential", ""),
]


def table(results):
    lines=["| Device and reading | Python | driftlet | Difference | Page status |",
           "|---|---:|---:|---:|---|"]
    selected=[]
    for label,case,reading,point in SELECTED:
        matches=[r for r in results["rows"] if r["case"]==case and r["reading"]==reading and point in r["point"]]
        if matches: selected.append((label,matches[0]))
    for label,r in sorted(selected,key=lambda x:-abs(x[1]["errorPercent"] or 0)):
        percent=r["errorPercent"]
        delta=f"{percent:+.3g}%" if percent is not None else f"{r['absoluteError']:+.3g} {r['unit']}"
        status=", ".join(dict.fromkeys(r["visibleCodes"])) or ("other status" if r["statusLine"] else "quiet")
        lines.append(f"| {label}, {r['reading']} ({r['point']}) | {r['python']:.8g} {r['unit']} | {r['driftlet']:.8g} {r['unit']} | {delta} | {status} |")
    return "\n".join(lines)


if __name__=="__main__":
    print(table(json.loads(Path(sys.argv[1] if len(sys.argv)>1 else "results.json").read_text())))
