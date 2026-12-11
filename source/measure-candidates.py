# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
import json
import math
import sys
from author import CARDINAL_PLANES, HERE, SLUG, descriptor_pass, decode_geometry, section_contours
from author import cavity, save, sha, WALL, SEAL_DIR, section_member

scope=sys.argv[1]
attempt=HERE/(sys.argv[2] if len(sys.argv)>2 else "native-f")
prior=HERE/"native-c"/"geometry"
models={
    "lvot":("qualified-outflow-candidates.json","lvot","long-axis-lvot","oblique-subvalvular-lvot",
            "Oblique long-axis left ventricular outflow and aortic annulus"),
    "rvot":("qualified-outflow-candidates.json","rvot","short-axis-ventricular","oblique-subpulmonary-rvot",
            "Oblique subpulmonary right ventricular outflow and pulmonary annulus"),
    "atrial":("true-atrial-scans.json","atrial","four-chamber-coronal","oblique-biatrial-venous-inflow",
              "Oblique paired right and left atrial venous inflow"),
    "atrial-right":("right-atrial-scans.json","atrial","four-chamber-coronal","oblique-right-atrial-venous-inflow",
                   "Oblique right atrial venous inflow"),
}
filename,field_scope,exact,key,label=models[scope]
rows=json.loads((prior/filename).read_bytes())[field_scope]
if scope in {"lvot","rvot"}:
    rows=[row for row in rows if row["isolatesOutflowAboveTransition"]]
    if scope=="lvot":
        rows.sort(key=lambda row:(-abs(row["plane"][0]),-row["loop"]["areaM2"]))
if scope=="atrial":
    rows=rows[:18]
mesh=decode_geometry(attempt/"geometry"/"export"/(SLUG+".10d"))
cuts={}
for i,row in enumerate(rows):
    loops=[r for r in section_contours(mesh,row["plane"]) if r["enclosedPositiveContour"]]
    count=2 if scope=="atrial" else 1
    if len(loops)!=count:
        continue
    cuts[f"candidate-{i:02}.json"]={**row,"scope":field_scope,"recheckedNativeMeshLoops":loops}
out=descriptor_pass(attempt,cuts,label=f"{scope}-candidate-bank")
reports={}
for name,row in cuts.items():
    doc=json.loads((out/name).read_bytes())
    lumen_iri={p["iri"] for p in doc["pick_groups"] if p["surface_region"]==2 and p["index_count"]>0}
    wall_iri={p["iri"] for p in doc["pick_groups"] if p["surface_region"]==1 and p["index_count"]>0}
    source=attempt/SEAL_DIR/field_scope/"export"/section_member(field_scope)
    passed=(doc["cut_wall_triangles"]>=200 and doc["lumen_triangles"]>=350 and wall_iri=={WALL}
            and lumen_iri=={cavity(field_scope)} and doc["source_sha256"]==sha(source))
    old_plane=CARDINAL_PLANES[exact]
    dot=sum(a*b for a,b in zip(old_plane,row["plane"]))
    wanted={**row,"passCountsAndBinding":passed,"wallTriangles":doc["cut_wall_triangles"],
            "lumenTriangles":doc["lumen_triangles"],"label":label,"sectionKey":key,
            "rosterView":exact,"angle":math.degrees(math.acos(min(1,abs(dot)))),
            "offset":abs(row["plane"][3]-old_plane[3]*(1 if dot>=0 else -1))}
    reports[name]=wanted
save(out.parent/"measurements.json",reports)
print(scope,[(key,row["lumenTriangles"]) for key,row in reports.items() if row["passCountsAndBinding"]],flush=True)
