# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
import json
import sys
from author import HERE, descriptor_pass, save

attempt=HERE/"native-c"
start=int(sys.argv[1])
end=int(sys.argv[2])
rows=json.loads((attempt/"geometry"/"true-atrial-scans.json").read_bytes())["atrial"]
cuts={f"candidate-{i:02}.json":{"scope":"atrial",**row} for i,row in enumerate(rows) if start<=i<end}
folder=descriptor_pass(attempt,cuts,label=f"atrial-only-alternates-{start:02}-{end:02}")
reports={}
for path in folder.glob("*.json"):
    obs=json.loads(path.read_bytes())
    row=cuts[path.name]
    reports[path.name]={**row,"lumenTriangles":obs["lumen_triangles"],"wallTriangles":obs["cut_wall_triangles"]}
save(folder.parent/"measurements.json",reports)
print([(name,row["lumenTriangles"],round(sum(c["areaM2"] for c in row["loops"])*1e6))
       for name,row in sorted(reports.items())],flush=True)
