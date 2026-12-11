# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
from pathlib import Path
import re

p=Path(__file__).with_name("author.py")
s=p.read_text(encoding="utf8")
template=Path("C:/github/synth/production/anatomy-wave63/pelvis-right-hip-lunate-r5/author.py").read_text(encoding="utf8")
for name in ("validate_overlay","reopen_overlay","preview_overlay","verify_overlay","read_cbor","verify_hmc_members"):
    fn=re.search(rf"^def {name}\(.*?(?=^def |^[A-Z][A-Z_]+ =|\Z)",template,re.M|re.S).group().rstrip()
    if name=="validate_overlay":
        fn=fn.replace("0.186","0.166").replace("SKL2 local coxal anchor graph","SKL2 cardiac valve registration")
        fn=fn.replace("Static reference anchor graph","Unmeasured excitation and contraction timing")
        fn=fn.replace("wave63-right-hip-author","wave64-heart-author").replace('[.02,.02,-.02,.02]','[.22,.22,-.22,.22]')
        fn=fn.replace('"data_ttl":(run/"element.n3").read_text(encoding="utf-8"),','"data_ttl":(run/"element.n3").read_text(encoding="utf-8"),')
        fn=fn.replace('    requests = [','    save(run/"parameter-ledger.json",{"subjectClass":"HumanAnatomy","fields":payload["fields"],"measuredGeometry":inspect_leaf(run/"export"/f"{SLUG}.10d"),"unknowns":list(CAVEATS)})\n    requests = [')
    s+="\n\n"+fn
s+="\n"
p.write_text(s,encoding="utf8")
