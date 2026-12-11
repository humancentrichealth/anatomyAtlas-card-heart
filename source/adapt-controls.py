# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
from pathlib import Path
p=Path(__file__).with_name("author.py")
s=p.read_text(encoding="utf8")
s=s.replace("""    a:isolatingAlternative {part(row["alternate"])} .""",
           """    a:isolatingAlternative {', '.join(part(key) for key in row["alternates"])} .""")
s=s.replace('    alternate: {q(row["alternate"])}\\n','    alternates: {q(row["alternates"])}\\n')
s=s.replace('    expected_controls={(f"{ASSET}#exact-{key}",f"{ASSET}#{row[\'alternate\']}") for key,row in exact.items()}',
            '    expected_controls={(f"{ASSET}#exact-{key}",f"{ASSET}#{alternate}") for key,row in exact.items() for alternate in row["alternates"]}')
s=s.replace('        "four-chamber-coronal": "oblique-biatrial-venous-inflow",\n        "short-axis-ventricular": "oblique-subpulmonary-rvot",\n        "long-axis-lvot": "oblique-subvalvular-lvot",',
            '        "four-chamber-coronal": [key for key,row in cuts.items() if row["scope"]=="atrial"],\n        "short-axis-ventricular": ["oblique-subpulmonary-rvot"],\n        "long-axis-lvot": ["oblique-subvalvular-lvot"],')
s=s.replace('cuts[alternatives[name]]["scope"]','cuts[alternatives[name][0]]["scope"]')
s=s.replace('"alternate":alternatives[name],','"alternates":alternatives[name],')
s=s.replace('    meta,fields=seal_checks(run)','''    screen=json.loads((attempt/"geometry"/"triangle-crossings.json").read_bytes())
    if screen["nonAdjacentCrossings"]:
        raise RuntimeError("The primary wall mesh failed full triangle-pair screening")
    separation=json.loads((attempt/"septal-field-topology.json").read_bytes())
    if not separation["leftAVPath"] or not separation["rightAVPath"] or separation["crossSideSignedCells"]:
        raise RuntimeError("The native field failed septal and bilateral AV topology checks")
    meta,fields=seal_checks(run)''')
s=s.replace('    write_handoff(run,attempt,strict,observations,meta,fields)',
            '    write_handoff(run,attempt,strict,observations,meta,{"fields":fields,"septalSeparation":separation})')
if 'row["alternate"]' in s:
    raise RuntimeError("Legacy singular alternate access")
p.write_text(s,encoding="utf8")
