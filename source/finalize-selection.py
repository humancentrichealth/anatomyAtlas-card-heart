# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
import json
import sys
from pathlib import Path
import author

reason={
    "lvot":"Rule 9a and 9d. The exact sagittal morphology view follows the open aortic-root margin. This companion intersects the actual subvalvular LVOT and adjoining LV, with one bounded positive cap. The same-side atrium lies outside the picked contour.",
    "rvot":"Rule 9a. The exact ventricular short axis crosses separate right and left cavities. This oblique companion crosses the right ventricular infundibulum and pulmonary annulus and has one bounded positive cap.",
    "atrial":"Rule 9a. The exact coronal control includes ventricular and atrial anatomy. The companion picks two independently bounded posterior atrial contours above both AV necks, identified together at the regional biatrial IRI. The interatrial wall separates their positive cells.",
}
attempt=author.HERE/"native-f"
options={}
for scope, selection in zip(("lvot","rvot","atrial"),sys.argv[1:]):
    directory=attempt/f"{scope}-candidate-bank"
    data=json.loads((directory/"measurements.json").read_bytes())
    name=f"candidate-{int(selection):02}.json"
    row=data[name]
    if not row["passCountsAndBinding"]:
        raise RuntimeError(f"{scope} fails native counts and binding at {name}")
    options[row["sectionKey"]]={**row,"reason":reason[scope],"candidateDescriptor":str(directory/"export"/name)}
if len(options)!=3:
    raise RuntimeError("Three independently adjudicated selection indexes required")
author.save(author.CUTS,{"sections":options})
author.finish(attempt,options)
