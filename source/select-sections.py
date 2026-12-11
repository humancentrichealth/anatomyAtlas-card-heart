# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
import json
import math
import sys

from author import HERE, CARDINAL_PLANES, SEAL_DIR, section_member, descriptor_pass, save, sha, cavity, WALL

attempt=HERE/"native-c"
geo=attempt/"geometry"
scope=sys.argv[1]
study=json.loads((geo/"qualified-outflow-candidates.json").read_bytes())
atrial=json.loads((geo/"true-atrial-scans.json").read_bytes())
if scope=="lvot":
    chosen=[row for row in study[scope] if row["isolatesOutflowAboveTransition"]]
    chosen.sort(key=lambda r:(-abs(r["plane"][0]),-r["loop"]["areaM2"]))
    baseline="long-axis-lvot"
    label="Oblique long-axis left ventricular outflow and aortic annulus"
    reason="The sagittal control follows the patent superior opening. This oblique view intersects a closed LV and LVOT contour at the subvalvular landmark and excludes the adjacent atrium above the AV crossover."
    key="oblique-subvalvular-lvot"
elif scope=="rvot":
    chosen=[row for row in study[scope] if row["isolatesOutflowAboveTransition"]]
    chosen.sort(key=lambda r:(-r["loop"]["areaM2"],-abs(r["plane"][1])))
    baseline="short-axis-ventricular"
    label="Oblique subpulmonary right ventricular outflow and pulmonary annulus"
    reason="The ventricular short axis crosses both ventricles. This oblique section tracks the right ventricular infundibulum and crosses the pulmonary annulus without a left ventricular or atrial lumen loop."
    key="oblique-subpulmonary-rvot"
else:
    chosen=atrial[scope]
    baseline="four-chamber-coronal"
    label="Oblique paired right and left atrial venous inflow"
    reason="The four-chamber control crosses ventricular and atrial anatomy. The paired posterior atrial loops here belong to the named biatrial region while staying physically separated by interatrial tissue. Two atrial compartments share the regional identity without implying a shared interior passage."
    key="oblique-biatrial-venous-inflow"
plans={f"candidate-{index:02}.json":{"scope":scope,**row} for index,row in enumerate(chosen[:10])}
folder=descriptor_pass(attempt,plans,label=f"{scope}-only-section-tests" if scope=="atrial" else f"{scope}-section-tests")
measurements={}
for child,row in plans.items():
    desc=json.loads((folder/child).read_bytes())
    picks={g["iri"] for g in desc["pick_groups"] if g["surface_region"]==2 and g["index_count"]>0}
    walls={g["iri"] for g in desc["pick_groups"] if g["surface_region"]==1 and g["index_count"]>0}
    source=attempt/SEAL_DIR/scope/"export"/section_member(scope)
    okay=(picks=={cavity(scope)} and walls=={WALL} and desc["source_sha256"]==sha(source)
          and desc["lumen_triangles"]>=350 and desc["cut_wall_triangles"]>=200)
    measurements[child]={"passesNative":okay,"wallTriangles":desc["cut_wall_triangles"],"lumenTriangles":desc["lumen_triangles"],
                         "plane":row["plane"],"geometry":row}
save(folder.parent/"measurements.json",measurements)
passed=[name for name,row in measurements.items() if row["passesNative"]]
if not passed:
    raise SystemExit(f"No geometry-qualified native {scope} candidate satisfied the cut gate.")
item=plans[passed[0]]
plane=item["plane"]
reference=CARDINAL_PLANES[baseline]
dot=sum(a*b for a,b in zip(plane,reference))
angle=math.degrees(math.acos(min(1,abs(dot))))
offset=abs(plane[-1]-(reference[-1] if dot>0 else -reference[-1]))
save(folder.parent/"selected.json",{key:{**item,"label":label,"reason":reason,"angle":angle,"offset":offset,
                                       "rosterView":baseline,"nativeEvidence":measurements[passed[0]]}})
print(scope,passed[0],measurements[passed[0]]["lumenTriangles"],flush=True)
