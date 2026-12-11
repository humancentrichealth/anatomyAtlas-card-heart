# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
from pathlib import Path
import re

root=Path(__file__).resolve().parent
target=root/'author.py'
text=target.read_text(encoding='utf-8-sig')
text=text.replace('points = json.dumps(rings,separators=(",",":"))','points = "["+",".join("["+",".join("["+",".join(f"{p:.8f}" for p in v)+"]" for v in ring)+"]" for ring in rings)+"]"')
text=text.replace('[radial(-.075,.026,-.002,.00012,.00012),outer[0]],caps=False,invert=True', '[[(.026,-.075,-.002)]*N,outer[0]],caps=False,invert=False')
text=text.replace('small=radial(rings[0][0]-.0005,rings[0][1],rings[0][2],.00015,.00015)','small=[(rings[0][1],rings[0][0]-.0005,rings[0][2])]*N')
text=text.replace('[small,inner[0]],invert=False','[small,inner[0]],invert=True')
text=text.replace('partition(split,axis_cut1,axis_cut2,12)','partition(split,axis_cut1,axis_cut2,36)')
text=text.replace('    # Close the tiny apical pole circles with planar native extrusion surfaces. The geometry\n    # builder below replaces the terminal point circles with matched planar cap lofts.\n    return blocks, parts','''    blocks.append(assemble_vibe("seamed_heart",parts))
    blocks.append(invoke("wall_mesh","manifold.realize_instances",
                         '{instances:{prototype:seamed_heart.mesh,points:[[0,0,0]]}}'))
    return blocks''')
gold=Path('C:/github/synth/production/anatomy-wave59/dig-enteric-wall-r2/author.py').read_text(encoding='utf-8-sig')
hip=Path('C:/github/synth/production/anatomy-wave63/pelvis-right-hip-lunate-r5/author.py').read_text(encoding='utf-8-sig')
fetal=Path('C:/github/synth/production/anatomy-wave62/fetal-early-organs-r2/author.py').read_text(encoding='utf-8-sig')
def function(source, name):
    return re.search(rf'^def {name}\(.*?(?=^def |^[A-Z][A-Z_]+ =|\Z)',source,re.M|re.S).group().rstrip()
for src,names in [(gold,['sha','pin','write_text','write_json']),
                  (fetal,['assemble_vibe']),
                  (hip,['native','invoke','seal','preflight','source','execute_vibe','cavity','section_member','inspect_leaf','save','sha_mesh','decode_geometry','section_contours','geometry_probe','renderer_graph'])]:
    text+='\n\n'+'\n\n'.join(function(src,name) for name in names)
text=text.replace('    denied = r', '    if any(Path(f).parent == HERE.parent.parent for f in re.findall(r\'"([^"\\n]+\\.q42)"\', vibe)):\n        raise RuntimeError("Vault output resolves to production root")\n    denied = r')
target.write_text(text+'\n',encoding='utf8')
