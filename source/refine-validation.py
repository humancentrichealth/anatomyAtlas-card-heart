# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
from pathlib import Path
p=Path(__file__).with_name("author.py")
s=p.read_text(encoding="utf8")
start=s.index("a:AssetShape a sh:NodeShape ;")
stop=s.index("\n''')",start)
s=s[:start]+"""a:AssetShape a sh:NodeShape .
a:AssetShape sh:targetClass a:AnatomicalAsset .
a:AssetShape sh:property a:HeartNamedCavities .
a:HeartNamedCavities sh:path a:namedCavity .
a:HeartNamedCavities sh:minCount 3 .
a:HeartNamedCavities sh:maxCount 3 .
a:HeartNamedCavities sh:nodeKind sh:IRI .
a:SectionShape a sh:NodeShape .
a:SectionShape sh:targetClass a:NamedSection .
a:SectionShape sh:property a:HeartSectionLumen .
a:SectionShape sh:property a:HeartSectionHash .
a:HeartSectionLumen sh:path a:intendedLumen .
a:HeartSectionLumen sh:minCount 1 .
a:HeartSectionLumen sh:maxCount 1 .
a:HeartSectionLumen sh:nodeKind sh:IRI .
a:HeartSectionHash sh:path a:sourceSHA256 .
a:HeartSectionHash sh:minCount 1 .
a:HeartSectionHash sh:maxCount 1 .
""".rstrip()+s[stop:]
s=s.replace('        f"    a:namedCavity {\', \'.join(f\'<{cavity(scope)}>\' for scope in CAVITIES)} ;",','')
anchor='    for key,label in channels.items():'
s=s.replace(anchor,'    rows.extend(f"{subject} a:namedCavity <{cavity(scope)}> ." for scope in CAVITIES)\n'+anchor)
s=s.replace('f"SELECT ?section ?lumen ?plane ?hash WHERE {{ ?section {p(\'intendedLumen\')} ?lumen ; {p(\'planeABCD\')} ?plane ; {p(\'sourceSHA256\')} ?hash . }}"','f"SELECT ?section ?lumen ?plane ?hash WHERE {{ ?section {p(\'intendedLumen\')} ?lumen . ?section {p(\'planeABCD\')} ?plane . ?section {p(\'sourceSHA256\')} ?hash . }}"')
s=s.replace('tract timing, perfusion','tract timing, perfusion')
anchor='    for exact_name, row in exact.items():'
s=s.replace(anchor,'''    rows.append(f"{subject} a:cardiacCycle {part('cycle-reference')} .")
    rows.append(f"{part('cycle-reference')} a a:QualitativeValveCycle ; rdfs:label \\"Illustrative cardiac cycle states for the SKL2 annulus anchors\\" .")
    phase_states=[
        ("filling","isovolumetric-contraction",("mitral-annulus","tricuspid-annulus")),
        ("isovolumetric-contraction","ejection",()),
        ("ejection","isovolumetric-relaxation",("aortic-annulus","pulmonary-annulus")),
        ("isovolumetric-relaxation","filling",()),
    ]
    annuli=("mitral-annulus","tricuspid-annulus","aortic-annulus","pulmonary-annulus")
    for phase,next_phase,patent in phase_states:
        rows.append(f"{part('cycle-reference')} a:includesState {part(phase)} .")
        rows.append(f"{part(phase)} a:nextState {part(next_phase)} .")
        for annulus in annuli:
            predicate="qualitativeValveOpen" if annulus in patent else "qualitativeValveClosed"
            rows.append(f"{part(phase)} a:{predicate} {part(annulus)} .")
'''+anchor)
p.write_text(s,encoding="utf8")
