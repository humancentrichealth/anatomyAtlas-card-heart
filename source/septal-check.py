# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
import sys
from collections import deque
from itertools import product
from struct import unpack_from
from author import HERE, SLUG, decode_geometry, section_contours, save, sha

run=HERE/(sys.argv[1] if len(sys.argv)>1 else "native-f")
field=run/"native-fields"/"lvot"/"export"/(SLUG+".sdfb")
geometry=run/"geometry"/"export"/(SLUG+".10d")
mesh=decode_geometry(geometry)
raw=field.read_bytes()
version,encoding,count=unpack_from("<HBxI",raw,4)
if raw[:4]!=b"SDFB" or version!=2 or encoding!=1:
    raise RuntimeError("This topology check requires a fixed-resolution indexed signed field.")
origin=unpack_from("<3f",raw,12)
spacing=unpack_from("<3f",raw,24)
scale=unpack_from("<f",raw,36)[0]
dims=tuple(k*8 for k in unpack_from("<3I",raw,40))
stride=(len(raw)-64)//count
bricks={}
for offset in range(64,len(raw),stride):
    x,y,z,lvl=unpack_from("<IIIB",raw,offset)
    if lvl!=0:
        raise RuntimeError("This topology check requires an unrefined indexed SDFB.")
    bricks[(x,y,z)]=offset+64


def distance(p):
    x,y,z=p
    at=bricks.get((x//8,y//8,z//8))
    return 32767*scale if at is None else unpack_from("<h",raw,at+2*(x%8+8*(y%8)+64*(z%8)))[0]*scale


def cell(p):
    return tuple(round((v-o)/d) for v,o,d in zip(p,origin,spacing))


def point(p):
    return tuple(o+d*i for i,o,d in zip(p,origin,spacing))


def intervals(ring,z):
    hits=[]
    for (ax,az),(bx,bz) in zip(ring,ring[1:]+ring[:1]):
        if (az>z)!=(bz>z):
            hits.append(ax+(bx-ax)*(z-az)/(bz-az))
    hits.sort()
    return list(zip(hits[::2],hits[1::2]))


interior=set()
levels=0
for y in range(dims[1]):
    _,py,_=point((0,y,0))
    if not -.070<py<.059:
        continue
    contours=section_contours(mesh,[0,1,0,-py],True)
    envelope=next(r for r in contours if not r["enclosedPositiveContour"])
    ring=envelope["points"]
    levels+=1
    for z in range(dims[2]):
        zz=point((0,0,z))[2]
        for lo,hi in intervals(ring,zz):
            for x in range(dims[0]):
                xx=point((x,0,0))[0]
                p=(x,y,z)
                if lo<xx<hi and distance(p)>0:
                    interior.add(p)

edges=[tuple(sign*s for s in bits) for bits in product((0,1),repeat=3)
       if any(bits) for sign in [-1,1]]

def region(seed):
    members={seed}
    pending=deque((seed,))
    while pending:
        p=pending.popleft()
        for edge in edges:
            q=tuple(a+b for a,b in zip(p,edge))
            if q in interior and q not in members:
                pending.append(q)
                members.add(q)
    return members


anchors={
    "leftVentricle": cell((.024,-.023,-.004)), "leftAtrium": cell((.032,.033,-.014)),
    "rightVentricle": cell((-.026,-.021,.011)), "rightAtrium": cell((-.033,.035,-.012)),
}
if not all(p in interior for p in anchors.values()):
    raise RuntimeError(f"Interior signed chamber landmark missing: {anchors}")
left=region(anchors["leftVentricle"])
right=region(anchors["rightVentricle"])
evidence={
    "fieldSha256":sha(field),"geometrySha256":sha(geometry),"testedHorizontalLevels":levels,
    "interiorEnvelopeYRangeM":[-.070,.059],"adjacencyEdges":len(edges),
    "anchorCoordinatesM":{k:point(v) for k,v in anchors.items()},
    "leftAVPath":anchors["leftAtrium"] in left,"rightAVPath":anchors["rightAtrium"] in right,
    "crossSideSignedCells":len(left & right),"leftPositiveCells":len(left),"rightPositiveCells":len(right),
    "definition":"Cut out the exterior and omitted terminal bands before flooding. Tested signed connectivity within the mesh's analytic outer envelope and fixed lattice."
}
save(run/"septal-field-topology.json",evidence)
print(evidence)
if not (evidence["leftAVPath"] and evidence["rightAVPath"] and not evidence["crossSideSignedCells"]):
    raise RuntimeError("Signed path or septal separation failed within measured extent.")
