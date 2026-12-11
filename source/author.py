# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Wave 64 four-chamber heart. Wave 59 enteric authoring workflow adapted for welded multiport lofts."""
import io
import json
import math
import os
import re
import subprocess
import sys
from collections import Counter, defaultdict
from hashlib import file_digest, sha256
from pathlib import Path
from struct import iter_unpack, unpack_from

HERE = Path(__file__).resolve().parent
SYNTH = Path("C:/github/synth/target-prod/debug/synth.exe")
SYNTH_SHA = "8f482ddbda9bf10644d927b88e6f6a25159f6f4ace2f8bcd087a06382a177e04"
JOB = "CARD-HEART"
PRODUCER = "w64-p3-four-chamber-heart"
ASSET = "urn:qualia:anatomy:medical-atlas:cardiac:adult-reference:adult-four-chamber-heart-atrial-ventricular-septum-and-valvular-annuli-skl2:r2"
SLUG = ASSET.split(":")[-2]
WALL = ASSET + "#myocardium-and-fibrous-annuli"
CAVITIES = {
    "lvot": ("left-ventricular-outflow-lumen", "Left ventricular outflow lumen"),
    "rvot": ("right-ventricular-pulmonary-lumen", "Right ventricular pulmonary lumen"),
    "atrial": ("biatrial-venous-inflow-lumen", "Biatrial venous inflow region"),
}
COPYRIGHT = "Copyright (c) 2026 Timothy Charles Holborn"
LICENSE = "CC BY-NC-ND 4.0"
LICENSE_URI = "https://creativecommons.org/licenses/by-nc-nd/4.0/"
RIGHTS = dict(copyright=COPYRIGHT, license=LICENSE, licenseIri=LICENSE_URI)
NOTICE = f"# {COPYRIGHT}\n# {LICENSE} {LICENSE_URI}\n"
SEAL_DIR = "native-fields"
PLANES = {}
N = 96


def radial(y, x, z, rx, rz, n=N, shape=0):
    result = []
    for k in range(n):
        t = math.tau*k/n
        c, s = math.cos(t), math.sin(t)
        r = 1 + shape*(0.53*math.cos(2*t+0.55) + 0.4*math.cos(3*t-0.68) + 0.35*math.sin(5*t))
        if abs(shape) > .04 and rx > .035:
            distance=lambda angle: abs(math.remainder(t-angle,math.tau))
            groove=.080*math.exp(-.5*(distance(1.55+.16*math.sin(27*y))/.13)**2)
            pad=.09*math.exp(-.5*(distance(2.48)/.35)**2)*math.exp(-.5*((y-.031)/.021)**2)
            right_auricular_wall=.23*math.exp(-.5*(distance(3.66)/.58)**2)*math.exp(-.5*((y-.043)/.017)**2)
            left_roof=.15*math.exp(-.5*(distance(5.54)/.55)**2)*math.exp(-.5*((y-.059)/.015)**2)
            r+=pad+right_auricular_wall+left_roof-groove
        result.append((x+rx*r*c, y, z+rz*r*s))
    return result


def phase(ring, y, x, z, rx, rz, shape=0):
    ax = sum(p[0] for p in ring)/len(ring)
    az = sum(p[2] for p in ring)/len(ring)
    result = []
    for px, _, pz in ring:
        t = math.atan2((pz-az), (px-ax))
        r = 1 + shape*(0.65*math.cos(2*t+0.56) + 0.43*math.cos(3*t-0.7))
        result.append((x+rx*r*math.cos(t),y,z+rz*r*math.sin(t)))
    return result


def partition(ring, index1, index2, segments, bow=0, depth_bow=0):
    p, q = ring[index1], ring[index2]
    seam = [tuple((1-f)*p[j]+f*q[j]+((bow if j==1 else depth_bow if j==2 else 0)*math.sin(math.pi*f))
                  for j in range(3)) for f in (i/segments for i in range(1,segments))]
    arc1 = ring[index1:index2+1]
    arc2 = ring[index2:]+ring[:index1+1]
    return arc1 + seam[::-1], arc2 + seam


def loft(name, rings, caps=False, invert=False, samples=3):
    if invert:
        rings = rings[::-1]
    points = "["+",".join("["+",".join("["+",".join(f"{p:.8f}" for p in v)+"]" for v in ring)+"]" for ring in rings)+"]"
    return invoke(name,"manifold.loft",'{' + f'sections:{points},interpolation:"cubic",samples:{samples},caps:{str(caps).lower()}' + '}')


def sample_loft_stations(rings, samples=3):
    rows=[rings[0]]
    def cubic(a,b,c,d,t):
        return .5*(2*b+(-a+c)*t+(2*a-5*b+4*c-d)*t*t+(-a+3*b-3*c+d)*t*t*t)
    for i in range(len(rings)-1):
        a,b,c,d=(rings[j] for j in (max(0,i-1),i,i+1,min(i+2,len(rings)-1)))
        for k in range(1,samples):
            rows.append([tuple(cubic(*values,k/samples) for values in zip(*points)) for points in zip(a,b,c,d)])
        rows.append(c)
    return rows


def ring_at_y(rings,y):
    for first,second in zip(rings,rings[1:]):
        lo,hi=first[0][1],second[0][1]
        if lo<=y<=hi:
            weight=(y-lo)/(hi-lo)
            return [((1-weight)*a+weight*b,y,(1-weight)*c+weight*d)
                    for (a,_,c),(b,_,d) in zip(first,second)]
    raise ValueError(f"Outflow registration station outside branch: {y}")


def geometry(components=False):
    blocks = [f"// {COPYRIGHT}\n// {LICENSE} {LICENSE_URI}", 'requires [capability("capability.invoke")];',
              "// Metres, X patient left, Y superior, Z anterior. Fibrous pericardial attachment frame."]
    outer = [radial(*r,shape=s) for *r,s in [
        (-.074,.026,-.002,.0028,.0026,.02),(-.069,.024,-.001,.012,.009,.09),
        (-.057,.018,.002,.027,.022,.11),(-.043,.013,.004,.041,.029,.16),
        (-.026,.009,.004,.051,.038,.20),(-.006,.005,.005,.060,.043,.25),
        (.012,.001,.005,.064,.046,.26),(.028,.000,.005,.065,.050,.25),
        (.043,-.001,.006,.062,.048,.23),(.054,-.001,.006,.057,.044,.18),
        (.061,.000,.005,.050,.041,.06)]]
    # The apex cap and exterior are a single native loft using a pole cap patch.
    blocks.append(loft("outer_wall",outer,caps=False))
    blocks.append(loft("apex_cap",[[(.026,-.075,-.002)]*N,outer[0]],caps=False,invert=False,samples=1))
    parts = ["outer_wall","apex_cap"]
    for side, rings, ostia in [
        ("left", [(-.062,.025,-.003,.0015,.002,.10),(-.052,.022,-.002,.011,.009,.12),
                  (-.037,.023,-.004,.020,.016,.14),(-.020,.025,-.005,.023,.024,.20),
                  (-.005,.025,-.004,.023,.027,.12),(.010,.026,-.004,.022,.027,.10)],
         {"anterior":[(.017,.016,.012,.012,.009,.10),(.026,.011,.017,.0115,.009,.08),
                       (.035,.013,.017,.013,.010,.16),(.059,.015,.015,.012,.010,.08),
                       (.091,.017,.013,.013,.012,.02)],
          "posterior":[(.015,.031,-.015,.014,.012,.12),(.020,.032,-.013,.0135,.014,.10),
                         (.029,.031,-.014,.020,.016,.18),(.041,.025,-.013,.021,.017,.19),
                         (.053,.022,-.017,.017,.014,.17),(.076,.022,-.020,.011,.009,.04)]}),
        ("right", [(-.050,-.008,.011,.0016,.0018,.10),(-.040,-.015,.010,.013,.012,.18),
                   (-.027,-.023,.011,.018,.014,.30),(-.008,-.028,.010,.020,.016,.30),
                   (.005,-.028,.012,.021,.021,.23),(.012,-.027,.012,.021,.022,.21)],
         {"anterior":[(.019,-.021,.026,.012,.010,.10),(.030,-.017,.026,.0125,.0105,.09),
                       (.038,-.017,.027,.0135,.0105,.14),(.059,-.017,.027,.013,.010,.10),
                       (.088,-.018,.025,.0135,.011,.03)],
          "posterior":[(.016,-.030,-.004,.014,.012,.10),(.021,-.032,-.006,.014,.013,.13),
                         (.030,-.035,-.010,.020,.016,.20),(.043,-.033,-.013,.020,.016,.19),
                         (.055,-.029,-.015,.016,.013,.14),(.077,-.022,-.019,.012,.009,.03)]}),
    ]:
        inner = [radial(*r[:-1],shape=r[-1]) for r in rings]
        parts.append(side+"_ventricular")
        blocks.append(loft(parts[-1],inner,invert=True))
        small=[(rings[0][1],rings[0][0]-.0005,rings[0][2])]*N
        parts.append(side+"_apical")
        blocks.append(loft(parts[-1],[small,inner[0]],invert=True,samples=1))
        for route, split in zip(("anterior","posterior"),partition(inner[-1],0,N//2,N//4)):
            name=side+"_"+route
            segments=[split]+[phase(split,*r) for r in ostia[route]]
            blocks.append(loft(name,segments,invert=True))
            parts.append(name)
            OPENINGS[name]=(segments,ostia[route][-1])
    outer_left, outer_right = partition(outer[-1],N//4,3*N//4,N//4)
    for side, split, axis_cut1, axis_cut2 in [
        ("right",outer_left, N//4, len(outer_left)-N//8),
        ("left",outer_right, N//4, len(outer_right)-N//8),
    ]:
        lo, hi = partition(split,axis_cut1,axis_cut2,36,depth_bow=-.008 if side=="left" else 0)
        for partition_ring in (lo,hi):
            route = "anterior" if sum(p[2] for p in partition_ring)/len(partition_ring) > .003 else "posterior"
            name=side+"_"+route
            segments,(py,px,pz,rx,rz,_) = OPENINGS[name]
            inner=segments[-1]
            if len(partition_ring)!=len(inner):
                raise RuntimeError(f"{name} rim counts {len(partition_ring)}/{len(inner)}")
            probe=phase(partition_ring,py,px,pz,rx,rz)
            first_angle=math.atan2(probe[0][2]-pz,probe[0][0]-px)
            shift=min(range(len(inner)),key=lambda k:abs(math.remainder(math.atan2(inner[k][2]-pz,inner[k][0]-px)-first_angle,math.tau)))
            def roll(points):
                return points[shift:]+points[:shift]
            def expand(ring, wall):
                cx=sum(p[0] for p in ring)/len(ring)
                cz=sum(p[2] for p in ring)/len(ring)
                return [(x+wall*(x-cx)/math.hypot(x-cx,z-cz),y,z+wall*(z-cz)/math.hypot(x-cx,z-cz))
                        for x,y,z in ring]
            lattice=sample_loft_stations(segments)
            collar_y=[.066,.071]
            if py>.083:
                collar_y.extend([.078,.084])
            collar_rows=[roll(expand(ring_at_y(lattice,y),.0044)) for y in collar_y if y<py-.002]
            external=roll(expand(inner,.0042))
            inner=roll(inner)
            parts.append(name+"_outer")
            blocks.append(loft(parts[-1],[partition_ring,*collar_rows,external],samples=3))
            parts.append(name+"_rim")
            blocks.append(loft(parts[-1],[external,inner],samples=2))
    for part in ("apex_cap","left_apical","right_apical"):
        clean=part+"_clean"
        blocks.append(invoke(clean,"manifold.realize_instances",
                             '{instances:{prototype:'+part+',points:[[0,0,0]]}}'))
        parts[parts.index(part)]=clean
    blocks.append(assemble_vibe("seamed_heart",parts))
    blocks.append(invoke("wall_mesh","manifold.realize_instances",
                         '{instances:{prototype:seamed_heart.mesh,points:[[0,0,0]]}}'))
    return blocks


OPENINGS = {}


def sha(path):
    return sha256(Path(path).read_bytes()).hexdigest()

def pin(path, expected=None):
    actual = sha(path)
    if expected and actual != expected:
        raise SystemExit(f"digest mismatch {path}\n expected {expected}\n actual   {actual}")
    return {"path": Path(path).as_posix(), "sha256": actual, "bytes": Path(path).stat().st_size}

def write_text(path, text, overwrite=False):
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists():
        prior = path.read_text(encoding="utf-8")
        if prior != text and not overwrite:
            raise SystemExit(f"refusing to overwrite differing {path}")
        if prior == text:
            return pin(path)
    path.write_text(text, encoding="utf-8", newline="\n")
    return pin(path)

def write_json(path, doc, overwrite=False):
    return write_text(path, json.dumps(doc, indent=2, ensure_ascii=False) + "\n", overwrite=overwrite)

def assemble_vibe(name, keys):
    parts = ",".join(f'{{key: "{key}", mesh: {key}}}' for key in keys)
    return f'let {name} = capability.invoke("hypermedia.manifold.sweep_assembly_profile", {{title: "{name}", parts: [{parts}]}});'

def native(args, log, check=True):
    if sha(SYNTH) != SYNTH_SHA:
        raise RuntimeError("Pinned Synth executable digest changed")
    env = dict(os.environ,SYNTH_INPUT_ROOT=r"C:\github",SYNTH_OUTPUT_ROOT=str(HERE))
    result = subprocess.run([str(SYNTH),*map(str,args)],cwd=HERE,env=env,
                            capture_output=True,encoding="utf-8",timeout=2400)
    log.write_text(result.stdout+"\n"+result.stderr,encoding="utf-8")
    if check and result.returncode:
        raise RuntimeError(f"Pinned Synth failed ({result.returncode}), see {log}")
    return result

def invoke(name, operation, args):
    return f'let {name} = capability.invoke("hypermedia.{operation}", {args});'

def seal(scope, resolution):
    return invoke("sealed","manifold.seal_sdf_brick_10d",
                  f'{{mesh:wall_mesh,entity_iri:"{ASSET}",wall_iri:"{WALL}",lumen_iri:"{cavity(scope)}",'
                  f'resolution:{resolution},padding:0.004,narrow_band_voxels:4.0}}')

def preflight(vibe):
    if any(Path(f).parent == HERE.parent.parent for f in re.findall(r'"([^"\n]+\.q42)"', vibe)):
        raise RuntimeError("Vault output resolves to production root")
    denied = r'boolean_3d"\s*,\s*\{[^}]*op\s*:\s*"union"|seal_leaf_assembly_10d|compile_vertebrate_anatomy_10d|import_mesh|fovea_cutter|scale\s*:\s*\[\s*-\d'
    if re.search(denied,vibe):
        raise RuntimeError("Generated Vibe contains a forbidden operation")

def source(blocks, resources, inputs=()):
    files=[f'{{key:"{filename}",resource:{resource}}}' for filename,resource in resources.items()]
    files += [f'{{key:"{name}",kind:"{kind}",input:"{name}"}}' for name,kind in inputs]
    return "\n".join([*blocks,"let mut asset = {files:["+",\n".join(files)+"]};",""])

def execute_vibe(folder,vibe,out,inputs=()):
    folder.mkdir(parents=True,exist_ok=True)
    preflight(vibe)
    file=folder/"source.vibe"
    if file.exists() and file.read_text(encoding="utf-8") != vibe:
        raise RuntimeError(f"Retain existing source and use a new run: {file}")
    if (folder/out).exists():
        if not (folder/"export").is_dir():
            raise RuntimeError(f"Existing native bundle lacks its export: {folder/out}")
        return
    file.write_text(vibe,encoding="utf-8")
    args=["produce","--profile","files","--quality-profile","production16","--source",file]
    for key,kind,path in inputs:
        args.extend(["--input",key,kind,path])
    native([*args,"--out",folder/out,"--export-dir",folder/"export"],folder/"produce.log")

def cavity(scope):
    return ASSET+"#"+CAVITIES[scope][0]

def section_member(scope):
    return f"{scope}-section-source.10d"

def inspect_leaf(path):
    raw = path.read_bytes()
    if raw[:6] != b"10d\0\2\0":
        raise RuntimeError(f"Expected v2 10D: {path}")
    table, count = unpack_from("<II", raw, 56)
    sections = {}
    for row in range(table, table + count*24, 24):
        offset, length = unpack_from("<II", raw, row+4)
        sections[raw[row]] = raw[offset:offset+length]
    identity = sections[15]
    typed = {unpack_from("<H", identity, row+8)[0]
             for row in range(112, len(identity), 48)}
    mesh = sections[1]
    flags, vertices, triangles = unpack_from("<HxxII", mesh)
    end = 40 + 6*vertices
    points = list(iter_unpack("<HHH", mesh[40:end]))
    faces = [tuple(points[index] for index in tri)
             for tri in iter_unpack("<HHH" if flags & 1 else "<III", mesh[end:])]
    edges = Counter()
    directed = Counter()
    incident = defaultdict(list)
    for index, (a, b, c) in enumerate(faces):
        for vertex in (a, b, c):
            incident[vertex].append(index)
        for edge in ((a,b), (b,c), (c,a)):
            edges[tuple(sorted(edge))] += 1
            directed[edge] += 1
    pending = set(range(len(faces)))
    shells = []
    while pending:
        active = [pending.pop()]
        six_volume = 0
        size = 0
        while active:
            i = active.pop()
            a, b, c = faces[i]
            size += 1
            six_volume += (a[0]*(b[1]*c[2]-b[2]*c[1])
                           - a[1]*(b[0]*c[2]-b[2]*c[0])
                           + a[2]*(b[0]*c[1]-b[1]*c[0]))
            for point in (a, b, c):
                for neighbor in incident[point]:
                    if neighbor in pending:
                        pending.remove(neighbor)
                        active.append(neighbor)
        shells.append({"triangles": size, "signedSixVolumeQuantized": six_volume})
    return {
        "meshTriangles": triangles, "meshVertices": vertices,
        "coordinateWeldedVertices": len(set(points)), "coordinateWeldedEdges": len(edges),
        "coordinateWeldedEulerCharacteristic": len(set(points))-len(edges)+triangles,
        "hasHolo": 0x306 in typed, "hasSdfb": 0x307 in typed and 0x18 in sections,
        "hasCbld": 0x305 in typed, "hasSkl2": 0x10 in sections, "hasAref": 0x301 in typed,
        "boundaryEdges": sum(n == 1 for n in edges.values()),
        "nonmanifoldEdges": sum(n > 2 for n in edges.values()),
        "unbalancedEdges": sum(directed[a,b] != directed[b,a] for a,b in edges),
        "degenerateFaces": sum(len(set(face)) < 3 for face in faces),
        "shells": sorted(shells, key=lambda shell: abs(shell["signedSixVolumeQuantized"]), reverse=True),
    }

def save(path, data):
    path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(json.dumps({**RIGHTS,**data},indent=2)+"\n",encoding="utf-8")

def sha_mesh(path):
    raw=path.read_bytes()
    table,count=unpack_from("<II",raw,56)
    for row in range(table,table+count*24,24):
        if raw[row]==1:
            offset,length=unpack_from("<II",raw,row+4)
            return sha256(raw[offset:offset+length]).hexdigest()
    raise RuntimeError(f"No inline mesh in {path}")

def decode_geometry(path):
    raw=path.read_bytes()
    table,count=unpack_from("<II",raw,56)
    entry=next(row for row in range(table,table+count*24,24) if raw[row]==1)
    offset,length=unpack_from("<II",raw,entry+4)
    mesh=raw[offset:offset+length]
    flags,_,nv,nt,*bounds=unpack_from("<HHII6f",mesh)
    end=40+nv*6
    coords=[tuple(lo+(hi-lo)*k/65535 for lo,hi,k in zip(bounds[:3],bounds[3:],vertex))
            for vertex in iter_unpack("<HHH",mesh[40:end])]
    faces=list(iter_unpack("<HHH" if flags&1 else "<III",mesh[end:]))
    if len(faces)!=nt:
        raise RuntimeError(f"Unexpected section mesh layout for {path}")
    return coords,faces

def section_contours(mesh, plane, retain_points=False):
    points, faces = mesh
    distances=[sum(a*b for a,b in zip(p,plane))+plane[3] for p in points]
    pivot=max(range(3),key=lambda i:abs(plane[i]))
    u,v=[i for i in range(3) if i != pivot]
    links=defaultdict(set)
    for a,b,c in faces:
        cross=[]
        for i,j in ((a,b),(b,c),(c,a)):
            di,dj=distances[i],distances[j]
            if (di < 0)==(dj < 0):
                continue
            t=di/(di-dj)
            cross.append(tuple(round(points[i][k]+t*(points[j][k]-points[i][k]),8) for k in (u,v)))
        if len(cross)==2 and cross[0] != cross[1]:
            a,b=cross
            links[a].add(b)
            links[b].add(a)
    if any(len(adj)!=2 for adj in links.values()):
        raise ValueError("Non-closed section intersection")
    unseen=set(links)
    rings=[]
    while unseen:
        first=unseen.pop()
        ring=[first]
        prev,current=first,min(links[first])
        while current != first:
            unseen.remove(current)
            ring.append(current)
            prev,current=current,next(p for p in links[current] if p!=prev)
        rings.append(ring)
    def inside(point, ring):
        x,y=point
        return sum((a[1]>y)!=(b[1]>y) and x<(b[0]-a[0])*(y-a[1])/(b[1]-a[1])+a[0]
                   for a,b in zip(ring,ring[1:]+ring[:1]))%2
    results=[]
    for ring in rings:
        nested=sum(inside(ring[0],other) for other in rings if other is not ring)%2==1
        area=abs(sum(a[0]*b[1]-b[0]*a[1] for a,b in zip(ring,ring[1:]+ring[:1])))/(2*abs(plane[pivot]))
        mins=[min(p[k] for p in ring) for k in range(2)]
        maxs=[max(p[k] for p in ring) for k in range(2)]
        results.append(dict(enclosedPositiveContour=nested,areaM2=area,
                            axes=[u,v],boundsM=[mins,maxs],vertices=len(ring)))
        if retain_points: results[-1]["points"] = ring
    return sorted(results,key=lambda row:-row["areaM2"])

def geometry_probe(run):
    blocks=geometry()
    blocks.append(invoke("primary","manifold.compile_10d",f'{{mesh:wall_mesh,entity_iri:"{ASSET}"}}'))
    execute_vibe(run,source(blocks,{SLUG+".10d":"primary"}),SLUG+".hmc")
    report=inspect_leaf(run/"export"/f"{SLUG}.10d")
    (run/"topology.json").write_text(json.dumps({**RIGHTS,**report},indent=2),encoding="utf-8")
    native(["preview","--asset",run/"export"/f"{SLUG}.10d","--out",run/"preview"],run/"preview.log")

def renderer_graph(field):
    from collections import deque
    from functools import lru_cache
    from itertools import product
    raw=field.read_bytes()
    version,encoding,count=unpack_from("<HBxI",raw,4)
    if raw[:4]!=b"SDFB" or version not in (2,3) or encoding!=1:
        raise ValueError(f"Unrecognized signed field: {field}")
    origin=unpack_from("<3f",raw,12)
    bases=unpack_from("<3f",raw,24)
    scale=unpack_from("<f",raw,36)[0]
    stride=(len(raw)-64)//count
    bricks={}
    for start in range(64,len(raw),stride):
        x,y,z,level=unpack_from("<IIIB",raw,start)
        bricks[level,x,y,z]=start+64
    top=max(k[0] for k in bricks)
    size=[(n*8-1)*2**top+1 for n in unpack_from("<3I",raw,40)]
    spacing=[d/2**top for d in bases]
    @lru_cache(maxsize=200000)
    def sdf(p, level=top):
        x,y,z=p
        key=(level,x//8,y//8,z//8)
        if key in bricks:
            return unpack_from("<h",raw,bricks[key]+2*(x%8+8*(y%8)+64*(z%8)))[0]*scale
        if level==0:
            return 32767*scale
        axes=[[(v//2,1.)] if not v%2 else [(v//2,.5),(v//2+1,.5)] for v in p]
        return sum(wx*wy*wz*sdf((i,j,k),level-1)
                   for (i,wx),(j,wy),(k,wz) in product(*axes))
    def cell(p):
        return tuple(max(0,min(n-1,round((w-o)/d)))
                     for w,o,d,n in zip(p,origin,spacing,size))
    def metres(p):
        return tuple(o+i*d for i,o,d in zip(p,origin,spacing))
    steps=[tuple(s*v for v in edge) for edge in product((0,1),repeat=3) if any(edge) for s in (-1,1)]
    def trace(a,b,permit):
        parent={a:None}
        queue=deque((a,))
        while queue:
            current=queue.popleft()
            if current==b:
                steps_taken=[]
                while current is not None:
                    steps_taken.append(current)
                    current=parent[current]
                return steps_taken[::-1]
            for edge in steps:
                p=tuple(i+j for i,j in zip(current,edge))
                if (p not in parent and all(0<=i<n for i,n in zip(p,size)) and permit(metres(p)) and sdf(p)>0):
                    parent[p]=current
                    queue.append(p)
        raise RuntimeError(f"Renderer positive path absent from {metres(a)} to {metres(b)}")

    branches={
        "leftAV": ((.024,-.023,-.004),(.032,.033,-.014),lambda p:p[0]>.001 and -.027<p[1]<.051),
        "rightAV": ((-.026,-.021,.011),(-.033,.035,-.012),lambda p:p[0]<-.003 and -.027<p[1]<.051),
        "leftAortic": ((.024,-.023,-.004),(.017,.093,.013),lambda p:p[0]>.001 and p[2]>.000 if p[1]>.016 else p[0]>.001),
        "rightPulmonary": ((-.026,-.021,.011),(-.018,.090,.025),lambda p:p[0]<-.002 and p[2]>.012 if p[1]>.020 else p[0]<-.002),
        "leftVenous": ((.032,.033,-.014),(.022,.079,-.020), lambda p:p[0]>.001 and p[2]<-.004 and p[1]>.025),
        "rightVenous": ((-.033,.035,-.012),(-.022,.080,-.019), lambda p:p[0]<-.002 and p[2]<-.003 and p[1]>.027),
    }
    routes={}
    failures={}
    for name,(origin_point,target,permit) in branches.items():
        a,b=cell(origin_point),cell(target)
        try:
            if sdf(a)<=0 or sdf(b)<=0:
                raise RuntimeError(f"Nonpositive route landmarks {sdf(a)}, {sdf(b)}")
            path=trace(a,b,permit)
            routes[name]={"pathM":[metres(p) for p in path],"minSignedDistanceM":min(sdf(p) for p in path)}
        except RuntimeError as error:
            failures[name]=str(error)
    septa={}
    for name,y,z in [("ventricular",-.017,.005),("atrial",.036,-.012)]:
        start=cell((-.031,y,z))
        stop=cell((.032,y,z))
        samples=[(metres((i,start[1],start[2]))[0],sdf((i,start[1],start[2]))) for i in range(start[0],stop[0]+1)]
        septa[name]={"samples":samples,"minimumDistanceM":min(sdf for _,sdf in samples)}
    # Bounding tissue by actual row extents prevents the distant exterior from connecting both
    # circulations in this interior-only connectivity check.
    shell_checks={}
    for y,z in [(-.024,.004),(.036,-.012)]:
        u,v=cell((-.026,y,z)),cell((.024,y,z))
        shell_checks[str(y)]=bool(sdf(u)>0 and sdf(v)>0)
    return dict(sha256=sha(field),dimensions=size,spacingM=spacing,refinementLevel=top,
                neighborCount=len(steps),openRoutes=routes,routeFailures=failures,septalSamples=septa,
                oppositeSeptalCavityLandmarksPositive=shell_checks)


def rig_source():
    joints=[f'{{iri:"{ASSET}",swing_twist_rad:[0.0,0.0,0.0,0.0]}}']
    for name, length, angle in [
        *( (fragment, 0., 0.) for fragment, label in CAVITIES.values() ),
        ("mitral-annulus",.025,.18),("tricuspid-annulus",.027,.20),
        ("aortic-annulus",.023,.22),("pulmonary-annulus",.025,.22),
    ]:
        joints.append(f'{{iri:"{ASSET}#{name}",parent:0,bone_length_m:{length:.5f},'
                      f'swing_twist_rad:[{angle:.4f},{angle:.4f},{-angle:.4f},{angle:.4f}],'
                      'epistemic_tier:6,observation_method:0,confidence_q8:141}')
    return invoke("rigged","kinetics.compile_skl2_rig","{source:sealed.asset,joints:["+",".join(joints)+"]}")


def field_zone(run,scope):
    folder=run/SEAL_DIR/scope
    blocks=geometry()
    blocks.append(seal(scope,56 if scope=="lvot" else 48))
    resources={section_member(scope):"sealed.asset",f"{scope}.sdfb":"sealed.field"}
    if scope=="lvot":
        blocks.append(rig_source())
        resources[SLUG+".10d"]="rigged.container_10d"
        resources[SLUG+".sdfb"]="sealed.field"
    execute_vibe(folder,source(blocks,resources),SLUG+".hmc")


CARDINAL_PLANES = {
    "four-chamber-coronal": (0.,0.,1.,0.),
    "short-axis-ventricular": (0.,1.,0.,.021),
    "long-axis-lvot": (1.,0.,0.,-.016),
}
CUTS = HERE/"cut-selection.json"
FMA = "http://purl.org/sig/ont/fma/fma7088"
UBERON = "http://purl.obolibrary.org/obo/UBERON_0000948"
FMA_VAULT = Path("C:/github/ontology/biomedical/FMA/fma.q42")
UBERON_VAULT = Path("C:/github/ontology/biomedical/uberon/uberon.q42")
GUIDELINE = "https://doi.org/10.1016/j.echo.2014.10.003"
NS = "https://schema.qualiadb.org/medical-atlas#"
SOURCES = (("fma",FMA,FMA_VAULT,"Heart@en"),("uberon",UBERON,UBERON_VAULT,"heart"))
CAVEATS = (
    "Adult teaching reference in a local pericardial frame, with synthetic control profiles and no subject dataset.",
    "Paired venous stumps abstract caval return on the right and pulmonary venous return on the left. Individual SVC, IVC and pulmonary vein ostia and appendage interiors are outside this model.",
    "Four open annular constrictions and SKL2 valve anchors represent the valve planes. Leaflet surfaces, chordae, papillary muscles, conductive tissue, cardiac-cycle timing, perfusion and physiological opening or closure remain outside this revision.",
    "The analytic interatrial partition represents bulk septal relief. Fossa ovalis detail, donor wall thickness and calibrated chamber volumes remain outside the measured scope.",
    "The pericardial containment and attachment identifiers register the frame. The containing pericardial geometry and organ placement in the thorax remain unmeasured.",
)
LABEL = "Adult four-chamber heart with atrial and ventricular septa and valvular annuli"


def confirm_identity(run):
    run.mkdir(exist_ok=True,parents=True)
    labels={}
    for key,iri,vault,label in SOURCES:
        query=f"SELECT ?label WHERE {{ <{iri}> <http://www.w3.org/2000/01/rdf-schema#label> ?label }}"
        result=native(["sparql","--vault",vault,"--query",query,"--format","json"],run/f"{key}-labels.log")
        values=[row["?label"] for row in json.loads(result.stdout)["bindings"]]
        if label not in values:
            raise RuntimeError(f"Expected {label} at {iri}: {values}")
        labels[key]={"iri":iri,"vault":str(vault),"vaultSha256":sha(vault),"labels":values}
    save(run/"identity.json",labels)
    return labels


def q(text):
    return json.dumps(text,ensure_ascii=False)


def numseq(items):
    return "["+", ".join(f"{v:.9f}".rstrip("0").rstrip(".") if v else "0" for v in items)+"]"


def descriptor_pass(attempt, cuts, label="native-descriptors"):
    folder=attempt/label
    blocks=[f"// {COPYRIGHT}\n// {LICENSE} {LICENSE_URI}",'requires [capability("capability.invoke")];']
    inputs={}
    resources={}
    for i,(key,row) in enumerate(cuts.items()):
        scope=row["scope"]
        filename=section_member(scope)
        inputs[filename]=(filename,"10d",attempt/SEAL_DIR/scope/"export"/filename)
        binding=f"descriptor_{i}"
        blocks.append(invoke(binding,"manifold.configure_interactive_cutaway",
                             '{source:'+q(filename)+',plane_abcd:'+numseq(row["plane"])))
        blocks[-1]=blocks[-1][:-2]+'});'
        resources[key]=binding+".descriptor"
    execute_vibe(folder,source(blocks,resources),SLUG+".hmc",list(inputs.values()))
    return folder/"export"


def prepare_overlay(run, attempt, cuts, exact, ontology):
    prefix=NOTICE+f"""@prefix a: <{NS}> .
@prefix rdfs: <http://www.w3.org/2000/01/rdf-schema#> .
@prefix dct: <http://purl.org/dc/terms/> .
@prefix skos: <http://www.w3.org/2004/02/skos/core#> .
"""
    channels={
        "right-atrium": "Right atrium",
        "right-ventricle": "Right ventricle",
        "left-atrium": "Left atrium",
        "left-ventricle": "Left ventricle",
        "interatrial-septum": "Interatrial septum",
        "interventricular-septum": "Interventricular septum",
        "mitral-annulus": "Mitral annulus",
        "tricuspid-annulus": "Tricuspid annulus",
        "aortic-annulus": "Aortic annulus",
        "pulmonary-annulus": "Pulmonary annulus",
        "aortic-root": "Aortic root",
        "pulmonary-trunk": "Pulmonary trunk",
        "caval-inflow-stump": "Caval inflow stump",
        "pulmonary-venous-inflow-stump": "Pulmonary venous inflow stump",
    }
    subject=f"<{ASSET}>"
    def part(ref):
        return f"<{ASSET}#{ref}>"
    ontology_links=", ".join(f"<{row['iri']}>" for row in ontology.values())
    rows=[
        f"{subject} a a:AnatomicalAsset ; rdfs:label {q(LABEL)} ; skos:exactMatch {ontology_links} ;",
        f"    dct:source <{GUIDELINE}> ; dct:license <{LICENSE_URI}> ; dct:rights {q(COPYRIGHT)} ;",
        '    a:parentCavity <urn:qualia:anatomy:cavity:pericardial> ;',
        '    a:suspendedBy <urn:qualia:anatomy:tether:fibrous-pericardium> ;',

        f"    a:anatomicalPart <{WALL}>, {', '.join(part(ref) for ref in channels)} ;",
        '    a:scopeNote '+", ".join(q(note) for note in CAVEATS)+' .',
        f"<{WALL}> a a:CardiacWall ; rdfs:label \"Myocardial and fibrous wall\" ; a:partOf {subject} .",
    ]
    rows.extend(f"{subject} a:namedCavity <{cavity(scope)}> ." for scope in CAVITIES)
    for key,label in channels.items():
        rows.append(f"{part(key)} a a:AnatomicalPart ; a:partOf {subject} ; rdfs:label {q(label)} .")
    for sequence in (("caval-inflow-stump","right-atrium","tricuspid-annulus","right-ventricle","pulmonary-annulus","pulmonary-trunk"),
                     ("pulmonary-venous-inflow-stump","left-atrium","mitral-annulus","left-ventricle","aortic-annulus","aortic-root")):
        for upstream,downstream in zip(sequence,sequence[1:]):
            rows.append(f"{part(upstream)} a:anatomicalOutletTo {part(downstream)} .")
    for scope,(fragment,label) in CAVITIES.items():
        refs={"atrial":["left-atrium","right-atrium"],"lvot":["left-ventricle","aortic-annulus","aortic-root"],
              "rvot":["right-ventricle","pulmonary-annulus","pulmonary-trunk"]}[scope]
        rows.append(f"<{cavity(scope)}> a a:NamedLumen ; a:partOf {subject} ; rdfs:label {q(label)} ; a:represents {', '.join(part(k) for k in refs)} .")
    rows.append(f"{subject} a:cardiacCycle {part('cycle-reference')} .")
    rows.append(f"{part('cycle-reference')} a a:QualitativeValveCycle ; rdfs:label \"Illustrative cardiac cycle states for the SKL2 annulus anchors\" .")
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
    for exact_name, row in exact.items():
        source_leaf=attempt/SEAL_DIR/row["scope"]/"export"/section_member(row["scope"])
        rows.append(f"""{part("exact-"+exact_name)} a a:MorphologySection ;
    rdfs:label {q(row["label"])} ; a:planeABCD {q(numseq(row["plane"]))} ;
    a:descriptorMember {q("outputs/diagnostics/"+exact_name+".json")} ;
    a:sourceSHA256 {q(sha(source_leaf))} ;
    a:selectionScope "Morphology control. Lumen groups are not assigned." ;
    a:isolatingAlternative {', '.join(part(key) for key in row["alternates"])} .""")
    for key,row in cuts.items():
        source_leaf=attempt/SEAL_DIR/row["scope"]/"export"/section_member(row["scope"])
        rows.append(f"""{part(key)} a a:NamedSection ;
    rdfs:label {q(row["label"])} ; a:intendedLumen <{cavity(row["scope"])}> ;
    a:planeABCD {q(numseq(row["plane"]))} ;
    a:directionDifferenceDegrees {row["angle"]:.6f} ; a:offsetM {row["offset"]:.8f} ;
    a:sourceSHA256 {q(sha(source_leaf))} ; a:selectionScope {q(row["reason"])} ;
    a:descriptorMember {q("outputs/sections/"+key+".json")} .""")
    text=prefix+"\n".join(rows)+"\n"
    for name in ("element",SLUG):
        write_text(run/f"{name}.n3",text)
        native(["compile","--source",run/f"{name}.n3","--format","n3","--out",run/f"{name}.q42"],run/f"compile-{name}.log")
    write_text(run/"authorship.n3",prefix+f'<{ASSET}> dct:rights {q(COPYRIGHT)} ; dct:license <{LICENSE_URI}> ; dct:rightsHolder <https://www.linkedin.com/in/ubiquitous/> .\n')
    write_text(run/"partonomy-rules.n3",prefix+"{ ?child a:partOf ?parent . ?parent a:partOf ?root . } => { ?child a:partOf ?root . } .\n")
    write_text(run/"element.shacl.ttl",prefix+'''
@prefix sh: <http://www.w3.org/ns/shacl#> .
a:AssetShape a sh:NodeShape .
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
''')
    write_text(run/"element.shex",NOTICE+f'''PREFIX a: <{NS}>
PREFIX rdfs: <http://www.w3.org/2000/01/rdf-schema#>
<Asset> {{ a:namedCavity @<Lumen> {{3}} ; a:anatomicalPart IRI + }}
<Lumen> {{ rdfs:label LITERAL ; a:partOf IRI }}
<Section> {{ a:intendedLumen @<Lumen> ; a:planeABCD LITERAL ; a:sourceSHA256 LITERAL }}
<Payload> @<LoadedHmcPayload> OR @<WireframeStub>
<LoadedHmcPayload> {{ a:containsSection @<Section> + }}
<WireframeStub> {{ rdfs:label LITERAL }}
''')
    manifest=NOTICE+f'''schema: yaml-ld-q42/v2
"@id": "{ASSET}"
"@type": HumanAnatomy
label: "{LABEL}"
license: "{LICENSE_URI}"
copyright: "{COPYRIGHT}"
parent_cavity_id: urn:qualia:anatomy:cavity:pericardial
suspended_by_id: urn:qualia:anatomy:tether:fibrous-pericardium
coordinate_frame: "+X patient left, +Y superior, +Z anterior, metres"
strata:
  L0: continuum wall and signed cavity field
  L1: SKL2 valve anchor registration
  L2: myocardial deformation outside measured scope
  L3: chemical kinetics outside measured scope
  L4: adult reference myocardium and fibrous morphology
  L5: whole-body registration outside measured scope
  L6: L6QuantumPhysics
primary: "outputs/{SLUG}.10d"
field: "outputs/{SLUG}.sdfb"
element_graph: "outputs/element.q42"
anatomical_graph: "outputs/{SLUG}.q42"
sections:
'''
    for name,row in cuts.items():
        manifest+=f'  {name}:\n    label: {q(row["label"])}\n    plane: {numseq(row["plane"])}\n    lumen: {q(cavity(row["scope"]))}\n    angle_degrees: {row["angle"]}\n    offset_metres: {row["offset"]}\n    reason: {q(row["reason"])}\n'
    manifest+="morphology_controls:\n"
    for name,row in exact.items():
        manifest+=f'  {name}:\n    plane: {numseq(row["plane"])}\n    alternates: {q(row["alternates"])}\n    mode: morphology_only\n    lumen_pick_enabled: false\n'
    write_text(run/"manifest.q42.yaml",manifest)
    write_text(run/"species.md",f"# {LABEL}\n\n{COPYRIGHT}\n\n{LICENSE} {LICENSE_URI}\n\n"+
               "\n\n".join(CAVEATS)+f"\n\nExam-plane and chamber-quantification reference. [Lang et al., 2015]({GUIDELINE}).\n")


def dissection(attempt):
    folder=attempt/"four-chamber-dissection"
    blocks=geometry()
    blocks.append(invoke("tissue","manifold.bisect_plane",
                         '{mesh:wall_mesh,plane_origin:[0,0,0],plane_normal:[0,0,1],'
                         'clear_outer:true,clear_inner:false,fill_cap:false}'))
    blocks.append(invoke("registered","manifold.compile_10d",f'{{mesh:tissue,entity_iri:"{ASSET}"}}'))
    name="four-chamber-coronal-tissue.10d"
    execute_vibe(folder,source(blocks,{name:"registered"}),SLUG+".hmc")
    native(["preview","--asset",folder/"export"/name,"--out",folder/"preview"],folder/"preview.log")


def produce_overlay(run, attempt, cuts, exact, descriptors):
    inputs={}
    records=[]
    def retain(key,kind,path,alias=None):
        alias=alias or key
        inputs.setdefault(alias,(alias,kind,path))
        records.append(f'{{key:{q(key)},kind:{q(kind)},input:{q(alias)}}}')
    primary=attempt/SEAL_DIR/"lvot"/"export"
    for scope in CAVITIES:
        folder=attempt/SEAL_DIR/scope
        retain(section_member(scope),"10d",folder/"export"/section_member(scope))
        retain(scope+".sdfb","sdfb",folder/"export"/(scope+".sdfb"))
        retain(f"authoring/{scope}.vibe","vibe",folder/"source.vibe")
    retain(SLUG+".10d","10d",primary/(SLUG+".10d"))
    retain(SLUG+".sdfb","sdfb",primary/"lvot.sdfb","lvot.sdfb")
    for name in cuts:
        member=f"sections/{name}.json"
        retain(member,"json",descriptors/member)
    for name in exact:
        member=f"diagnostics/{name}.json"
        retain(member,"json",descriptors/member)
    retain("authoring/section-descriptors.vibe","vibe",descriptors.parent/"source.vibe")
    dissection_leaf=attempt/"four-chamber-dissection"/"export"/"four-chamber-coronal-tissue.10d"
    if dissection_leaf.is_file():
        retain("dissection/four-chamber-coronal-tissue.10d","10d",dissection_leaf)
    for key,kind in {
        "element.n3":"n3","element.q42":"q42",SLUG+".n3":"n3",SLUG+".q42":"q42",
        "authorship.n3":"n3","partonomy-rules.n3":"n3","manifest.q42.yaml":"yaml",
        "element.shacl.ttl":"ttl","element.shex":"text","species.md":"text","identity.json":"json",
    }.items():
        retain(key,kind,run/key)
    vibe=f'// {COPYRIGHT}\n// {LICENSE} {LICENSE_URI}\nrequires [capability("capability.invoke")];\n'
    vibe+="let mut asset = {files:[\n"+",\n".join(records)+"]};\n"
    execute_vibe(run,vibe,SLUG+".hmc",list(inputs.values()))
    return [row[0] for row in inputs.values()]


def verify_graphs(run,cuts,exact):
    p=lambda predicate:f"<{NS}{predicate}>"
    queries={
        "cavities":f"SELECT ?lumen WHERE {{ <{ASSET}> {p('namedCavity')} ?lumen }}",
        "sections":f"SELECT ?section ?lumen ?plane ?hash WHERE {{ ?section {p('intendedLumen')} ?lumen . ?section {p('planeABCD')} ?plane . ?section {p('sourceSHA256')} ?hash . }}",
        "exactControls":f"SELECT ?exact ?alternate WHERE {{ ?exact {p('isolatingAlternative')} ?alternate . }}",
    }
    docs={}
    for stem in ("element",SLUG):
        docs[stem]={}
        for key,query in queries.items():
            response=native(["sparql","--vault",run/f"{stem}.q42","--query",query,"--limit",20,"--format","json"],run/f"sparql-{stem}-{key}.log")
            docs[stem][key]=sorted(json.loads(response.stdout)["bindings"],key=lambda row:json.dumps(row,sort_keys=True))
    expected_cavities={cavity(scope) for scope in CAVITIES}
    expected_cuts={(f"{ASSET}#{key}",cavity(row["scope"]),numseq(row["plane"]),sha(run/"export"/section_member(row["scope"])))
                   for key,row in cuts.items()}
    expected_controls={(f"{ASSET}#exact-{key}",f"{ASSET}#{alternate}") for key,row in exact.items() for alternate in row["alternates"]}
    observed=docs["element"]
    parity=(observed==docs[SLUG] and {row["?lumen"] for row in observed["cavities"]}==expected_cavities
            and {(row["?section"],row["?lumen"],row["?plane"],row["?hash"]) for row in observed["sections"]}==expected_cuts
            and {(row["?exact"],row["?alternate"]) for row in observed["exactControls"]}==expected_controls)
    save(run/"graph-parity.json",{"parity":parity,"vaults":docs})
    if not parity:
        raise RuntimeError("Q42 cavity, section or exact-control parity failed")


def cavity_iri_gate(run,cuts,exact):
    export=run/"export"
    primary=export/f"{SLUG}.10d"
    primary_raw=primary.read_bytes()
    matched={scope:cavity(scope).encode() in primary_raw for scope in CAVITIES}
    reports={}
    mesh=decode_geometry(primary)
    for name,row in cuts.items():
        path=export/"sections"/f"{name}.json"
        desc=json.loads(path.read_bytes())
        leaf=export/section_member(row["scope"])
        lumen={g["iri"] for g in desc["pick_groups"] if g["surface_region"]==2 and g["index_count"]>0}
        wall={g["iri"] for g in desc["pick_groups"] if g["surface_region"]==1 and g["index_count"]>0}
        contour=section_contours(mesh,row["plane"])
        okay=(lumen=={cavity(row["scope"])} and WALL in wall and sha(leaf)==desc["source_sha256"]
              and desc["cut_wall_triangles"]>=200 and desc["lumen_triangles"]>=350)
        reports[name]={**row,"pass":okay,"target":cavity(row["scope"]),
                       "sourceSha256":sha(leaf),"source":str(leaf),
                       "wallTriangles":desc["cut_wall_triangles"],"lumenTriangles":desc["lumen_triangles"],
                       "planeContours":contour,"descriptor":str(path)}
    exact_reports={}
    for name,row in exact.items():
        path=export/"diagnostics"/f"{name}.json"
        desc=json.loads(path.read_bytes())
        exact_reports[name]={**row,"descriptor":str(path),"wallTriangles":desc["cut_wall_triangles"],
                             "lumenTrianglesInRawDecoder":desc["lumen_triangles"],
                             "lumenPickEnabled":False,"planeContours":section_contours(mesh,row["plane"])}
    passed=all(matched.values()) and all(row["pass"] for row in reports.values())
    save(run/"cavity-iri-gate.json",{"pass":passed,"primaryStringTable":matched,"sections":reports,"exactControls":exact_reports})
    if not passed:
        raise RuntimeError(f"Selected native cutaway gate failed: {[(k,v['pass']) for k,v in reports.items()]}")
    return reports


def write_handoff(run, attempt, strict, cuts, metrics, graph):
    artifact_paths=[p for p in run.rglob("*") if p.is_file() and "strict" not in p.relative_to(run).parts]
    artifact_paths.extend([strict,HERE/"author.py",HERE/"plane-study.py",HERE/"select-sections.py",HERE/"septal-check.py",HERE/"measure-candidates.py",HERE/"finalize-selection.py",HERE/"cut-selection.json"])
    artifact_paths.extend(p for p in attempt.rglob("*") if p.is_file() and p.suffix not in {".hmc",".lock"})
    artifact_paths.extend(vault for _,_,vault,_ in SOURCES)
    artifacts=[{"path":str(path.resolve()),"sha256":sha(path)} for path in sorted(set(artifact_paths))]
    save(HERE/"producer-handoff.json",{
         "schema":"qualia.anatomy.producer-handoff/v1","job":JOB,"assetId":ASSET,"producer":PRODUCER,
         "candidateRun":"canonical","geometryAttempt":attempt.name,"hmc":str(run/(SLUG+".hmc")),
         "candidateMember":f"outputs/{SLUG}.10d","reopenMatch":sha(run/(SLUG+".hmc"))==sha(strict),
         "meshTriangleCount":metrics["meshTriangles"],"sections":cuts,"fieldTopology":graph,
         "nativeReview":"Three native primary views and registered four-chamber tissue dissection. Prior exterior and collar crossings rejected and retained in native-b through native-e.",
         "openScope":CAVEATS,"artifacts":artifacts,
    })


def validate_overlay(run):
    model_inputs = {
        "height_or_length_m": (0.166, "Derived"),
        "body_mass_kg": ("No body mass claim", "ModelAssumption"),
        "cortical_bmd_g_cm3": ("Cortical mineral density is outside the model", "ModelAssumption"),
        "kinematic_solver_regime": ("SKL2 cardiac valve registration", "ModelAssumption"),
        "joint_swing_twist_limits": ([.22,.22,-.22,.22], "ModelAssumption"),
        "musculotendon_actuation_pathways": ("Unmeasured excitation and contraction timing", "ModelAssumption"),
        "multiscale_strata_l0_l6": (["L0","L1","L2","L3","L4","L5","L6QuantumPhysics"], "Derived"),
    }
    payload = {
        "subject_class":"HumanAnatomy",
        "asset_10d_path":str(run/"export"/f"{SLUG}.10d"),
        "fields":[{"name":name,"value":value,"claim_basis":basis}
                  for name,(value,basis) in model_inputs.items()],
        "data_ttl":(run/"element.n3").read_text(encoding="utf-8"),
        "shapes_ttl":(run/"element.shacl.ttl").read_text(encoding="utf-8"),
    }
    save(run/"parameter-ledger.json",{"subjectClass":"HumanAnatomy","fields":payload["fields"],"measuredGeometry":inspect_leaf(run/"export"/f"{SLUG}.10d"),"unknowns":list(CAVEATS)})
    requests = [
        {"jsonrpc":"2.0","id":1,"method":"initialize","params":{
            "protocolVersion":"2025-03-26","capabilities":{},
            "clientInfo":{"name":"wave64-heart-author","version":"1"}}},
        {"jsonrpc":"2.0","method":"notifications/initialized"},
        {"jsonrpc":"2.0","id":2,"method":"tools/call","params":{
            "name":"synth_validate_model","arguments":payload}},
    ]
    if sha(SYNTH) != SYNTH_SHA:
        raise RuntimeError("Pinned Synth executable digest changed")
    env = dict(os.environ, SYNTH_INPUT_ROOT=r"C:\github", SYNTH_OUTPUT_ROOT=str(HERE))
    result = subprocess.run([str(SYNTH),"mcp"],cwd=HERE,env=env,
                            input="\n".join(map(json.dumps,requests))+"\n",
                            capture_output=True,encoding="utf-8",timeout=180)
    (run/"validate.log").write_text(result.stdout+"\n"+result.stderr,encoding="utf-8")
    if result.returncode:
        raise RuntimeError(f"Pinned Synth validation failed, see {run/'validate.log'}")
    messages = [json.loads(line) for line in result.stdout.splitlines() if line.startswith("{")]
    response = next(message for message in messages if message.get("id") == 2)
    if response.get("error") or response["result"].get("isError"):
        raise RuntimeError(f"Pinned Synth model validation error: {response}")
    content = response["result"].get("structuredContent")
    if content is None:
        content = json.loads(response["result"]["content"][0]["text"])
    if content.get("status") != "pass":
        raise RuntimeError(f"Pinned Synth model validation did not pass, see {run/'validate.log'}")
    return content

def reopen_overlay(run):
    strict=run/"strict"
    strict.mkdir(exist_ok=True)
    main=run/f"{SLUG}.hmc"
    replay=strict/main.name
    if not replay.exists():
        native(["produce","--reopen",main,"--out",replay,"--export-dir",strict/"export"],run/"reopen.log")
    if sha(replay)!=sha(main):
        raise RuntimeError("Strict reopen is not byte-equal")
    return replay

def preview_overlay(run):
    primary=run/"export"/f"{SLUG}.10d"
    names=("front-view-assumed.png","side-view-assumed.png","three-quarter-view-assumed.png")
    if all((run/"preview"/name).exists() for name in names):
        return
    native(["preview","--asset",primary,"--out",run/"preview","--hmc",run/f"{SLUG}.hmc",
            "--asset-key",f"outputs/{SLUG}.10d"],run/"preview.log")

def verify_overlay(run):
    result=native(["verify-outputs",run/"export"],run/"verify.log")
    report=json.loads(result.stdout)
    if report["overall_technical_status"]!="pass":
        raise RuntimeError(f"Native output verification failed: {run/'verify.log'}")
    return report

def read_cbor(stream):
    # QBDL v1 writes a definite-length CBOR footer.
    def take(count):
        data = stream.read(count)
        if len(data) != count:
            raise ValueError("Truncated CBOR footer")
        return data

    header = take(1)[0]
    kind, extra = divmod(header, 32)
    if extra >= 28:
        raise ValueError("Unsupported CBOR header")
    value = extra if extra < 24 else int.from_bytes(take(1 << (extra - 24)), "big")
    if kind == 0:
        return value
    if kind == 1:
        return -1 - value
    if kind == 2:
        return take(value)
    if kind == 3:
        return take(value).decode("utf-8")
    if kind == 4:
        return [read_cbor(stream) for _ in range(value)]
    if kind == 5:
        return {read_cbor(stream): read_cbor(stream) for _ in range(value)}
    if kind == 7 and extra in (20, 21, 22):
        return {20: False, 21: True, 22: None}[extra]
    raise ValueError("Unsupported CBOR type in package index")

def verify_hmc_members(bundle, export, names):
    """Verify native bundle contents against their indexed and exported bytes."""
    verified = {}
    with bundle.open("rb") as stream:
        header = stream.read(64)
        version, flags, count, start, size, total = unpack_from("<HHIQQQ", header, 4)
        if header[:4] != b"QBDL" or version != 1 or total != bundle.stat().st_size or start+size != total:
            raise RuntimeError(f"Invalid QBDL bundle structure: {bundle}")
        stream.seek(start)
        index = io.BytesIO(stream.read(size))
        rows = read_cbor(index)
        entries = {row["key"]:row for row in rows}
        if count != len(entries) or index.tell() != size:
            raise RuntimeError(f"Invalid QBDL member index: {bundle}")
        for name in names:
            key = "outputs/" + name
            row = entries[key]
            offset,length = row["offset"],row["length"]
            if offset < 64 or offset%(4096 if flags & 1 else 64) or offset+length > start:
                raise RuntimeError(f"Invalid QBDL member extent: {key}")
            stream.seek(offset)
            data = stream.read(length)
            digest = sha256(data).hexdigest()
            if digest != bytes(row["sha256"]).hex() or digest != sha(export/name):
                raise RuntimeError(f"QBDL member digest mismatch: {key}")
            verified[key] = digest
    return verified


def make_exact_controls(cuts):
    alternatives={
        "four-chamber-coronal": [key for key,row in cuts.items() if row["scope"]=="atrial"],
        "short-axis-ventricular": ["oblique-subpulmonary-rvot"],
        "long-axis-lvot": ["oblique-subvalvular-lvot"],
    }
    labels={
        "four-chamber-coronal":"Exact coronal four-chamber morphology",
        "short-axis-ventricular":"Exact ventricular short-axis morphology",
        "long-axis-lvot":"Exact local sagittal LVOT morphology",
    }
    reasons={
        "four-chamber-coronal":"The common coronal view shows ventricles, AV necks and atria. Single-label picking would not identify those spaces correctly.",
        "short-axis-ventricular":"The exact short axis crosses distinct LV and RV cavities with intervening septal tissue.",
        "long-axis-lvot":"The exact sagittal view follows the aortic root toward its open terminal margin. The lumen does not form a closed section loop.",
    }
    return {name:{"scope":cuts[alternatives[name][0]]["scope"],"plane":plane,"label":labels[name],
                  "alternates":alternatives[name],"reason":reasons[name]} for name,plane in CARDINAL_PLANES.items()}




def axial_intersections(mesh, y, z):
    points, triangles=mesh
    hits=[]
    for i,j,k in triangles:
        a,b,c=(points[v] for v in (i,j,k))
        # Intersect an X-axis ray by barycentrics in the YZ projection.
        by,bz=b[1]-a[1],b[2]-a[2]
        cy,cz=c[1]-a[1],c[2]-a[2]
        det=by*cz-bz*cy
        if abs(det)<1e-13:
            continue
        ey,ez=y-a[1],z-a[2]
        u=(ey*cz-ez*cy)/det
        v=(by*ez-bz*ey)/det
        if min(u,v,1-u-v)>=-1e-9:
            hits.append(a[0]+u*(b[0]-a[0])+v*(c[0]-a[0]))
    return sorted(set(round(x,8) for x in hits))


def measured_clearance(mesh):
    notes={}
    for name,y,z in (("ventricular",-.017,.005),("atrial",.036,-.012)):
        xs=axial_intersections(mesh,y,z)
        if len(xs)!=6:
            raise RuntimeError(f"Expected exterior and two cavity intervals across {name} septum, got {xs}")
        notes[name]={"stationYZM":[y,z],"sixSurfaceIntersectionsM":xs,
                     "myocardialSeptalClearanceM":xs[3]-xs[2],
                     "leftFreeWallM":xs[5]-xs[4],"rightFreeWallM":xs[1]-xs[0]}
    return notes

def seal_checks(run):
    export=run/"export"
    primary=export/(SLUG+".10d")
    meta=inspect_leaf(primary)
    paths=[primary]+[export/section_member(scope) for scope in CAVITIES]
    hashes={path.name:sha_mesh(path) for path in paths}
    required=(meta["hasHolo"] and meta["hasSdfb"] and meta["hasCbld"] and meta["hasSkl2"]
              and not meta["hasAref"] and meta["meshTriangles"]>=4500 and len(meta["shells"])==1)
    closed=(not any(meta[key] for key in ("boundaryEdges","nonmanifoldEdges","unbalancedEdges","degenerateFaces"))
            and meta["coordinateWeldedEulerCharacteristic"]==-2)
    if not required or not closed or len(set(hashes.values()))!=1:
        raise RuntimeError(f"Primary/seal gates failed: {meta} {hashes}")
    fields={scope:renderer_graph(export/(scope+".sdfb")) for scope in CAVITIES}
    save(run/"measured-topology.json",{"primary":meta,"sharedInlineMeshHashes":hashes,"fields":fields,"actualSurfaceClearances":measured_clearance(decode_geometry(primary))})
    return meta,fields


def finish(attempt,cuts):
    run=HERE/"canonical"
    if run.exists():
        raise RuntimeError("Canonical path already exists; retain the prior attempt before a replacement.")
    run.mkdir()
    exact=make_exact_controls(cuts)
    descriptors=descriptor_pass(attempt,{
        **{f"sections/{key}.json":row for key,row in cuts.items()},
        **{f"diagnostics/{key}.json":row for key,row in exact.items()},
    },label="native-descriptors-verified")
    ontology=confirm_identity(run)
    prepare_overlay(run,attempt,cuts,exact,ontology)
    produce_overlay(run,attempt,cuts,exact,descriptors)
    return verify_existing(run,attempt,cuts,exact)

def verify_existing(run,attempt,cuts,exact):
    names=[SLUG+".10d",SLUG+".sdfb","element.q42",SLUG+".q42",
           *[f"sections/{name}.json" for name in cuts],*[section_member(scope) for scope in CAVITIES]]
    verify_hmc_members(run/(SLUG+".hmc"),run/"export",names)
    strict=reopen_overlay(run)
    preview_overlay(run)
    verify_overlay(run)
    validate_overlay(run)
    verify_graphs(run,cuts,exact)
    screen=json.loads((attempt/"geometry"/"triangle-crossings.json").read_bytes())
    if screen["nonAdjacentCrossings"]:
        raise RuntimeError("The primary wall mesh failed full triangle-pair screening")
    separation=json.loads((attempt/"septal-field-topology.json").read_bytes())
    if not separation["leftAVPath"] or not separation["rightAVPath"] or separation["crossSideSignedCells"]:
        raise RuntimeError("The native field failed septal and bilateral AV topology checks")
    meta,fields=seal_checks(run)
    observations=cavity_iri_gate(run,cuts,exact)
    for name, field in fields.items():
        if field["routeFailures"] or max(data["minimumDistanceM"] for data in field["septalSamples"].values())>=0:
            raise RuntimeError(f"Unresolved signed routes or septa in {name}: {field['routeFailures']}")
    technical={"sections":observations,"mesh":meta,"fieldTopology":{"fields":fields,"septalSeparation":separation},
               "strictHmc":str(strict),"reopenMatch":True}
    save(run/"producer-technical-evidence.json",technical)
    if (run/"visual-review.json").is_file():
        write_handoff(run,attempt,strict,observations,meta,technical["fieldTopology"])


if __name__=="__main__":
    finish(HERE/"native-f",json.loads(CUTS.read_text(encoding="utf-8"))["sections"])
