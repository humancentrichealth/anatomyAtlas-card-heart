# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
import json
import shutil
from author import HERE, CUTS, SEAL_DIR, CAVITIES, SLUG, section_member
from author import confirm_identity, prepare_overlay, validate_overlay, verify_graphs, make_exact_controls

attempt=HERE/"native-c"
run=attempt/"shape-parser-trial"
run.mkdir(exist_ok=True)
sub=run/"export"
sub.mkdir(exist_ok=True)
cuts=json.loads(CUTS.read_bytes())["sections"]
exact=make_exact_controls(cuts)
labels=confirm_identity(run)
prepare_overlay(run,attempt,cuts,exact,labels)
for scope in CAVITIES:
    name=section_member(scope)
    shutil.copyfile(attempt/SEAL_DIR/scope/"export"/name,sub/name)
shutil.copyfile(attempt/SEAL_DIR/"lvot"/"export"/(SLUG+".10d"),sub/(SLUG+".10d"))
verify_graphs(run,cuts,exact)
validate_overlay(run)
