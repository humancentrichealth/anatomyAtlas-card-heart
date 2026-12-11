# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
import math
from itertools import product

from author import HERE, SLUG, CARDINAL_PLANES, section_contours, decode_geometry, save

def normal(a,b,c,d):
    length=math.sqrt(a*a+b*b+c*c)
    return [round(v/length,9) for v in (a,b,c,d)]

def examine(mesh, plane):
    rows=section_contours(mesh,plane)
    return [r for r in rows if r["enclosedPositiveContour"]]

def category(row, plane):
    indices=row["axes"]
    pivot=next(i for i in range(3) if i not in indices)
    center=[0.,0.,0.]
    for i,j in enumerate(indices):
        center[j]=sum(b[i] for b in row["boundsM"])/2
    center[pivot]=-(plane[3]+sum(plane[j]*center[j] for j in indices))/plane[pivot]
    x,y,z=center
    if y<.015:
        return "lv" if x>0 else "rv"
    if z<-.003:
        return "la" if x>0 else "ra"
    return "lvot" if x>0 else "rvot"

def candidates():
    for target, options in (
      ("lvot", ((.4,.55,.7),(1.,),(.09,.2,.35),(.072,.078,.083,.088))),
      ("rvot", ((-.4,-.55,-.7),(1.,),(.09,.2,.35),(.072,.077,.082,.087))),
      ("atrial", ((-.12,0.,.12),(1.,),(-1.0,-1.4,-1.8,-2.2),(.050,.056,.062,.068))),
    ):
        for x,y,z,offset in product(*options):
            yield target,normal(x,y,z,-offset)

def scan():
    folder=HERE/"native-c"/"geometry"
    mesh=decode_geometry(folder/"export"/(SLUG+".10d"))
    exact={}
    for name,plane in CARDINAL_PLANES.items():
        rows=section_contours(mesh,plane)
        exact[name]={"plane":plane,"loops":rows,"types":[category(row,plane) for row in rows if row["enclosedPositiveContour"]]}
    save(folder/"cardinal-contours.json",exact)
    sections={}
    for target,plane in candidates():
        try:
            rows=examine(mesh,plane)
        except ValueError:
            continue
        classes=[category(row,plane) for row in rows]
        if ((target=="atrial" and sorted(classes)==["la","ra"]) or classes==[target]):
            sections.setdefault(target,[]).append({"plane":plane,"types":classes,"loops":rows})
    for target,rows in sections.items():
        rows.sort(key=lambda r:sum(c["areaM2"] for c in r["loops"]),reverse=True)
    save(folder/"selection-scans.json",sections)
    print({key:len(values) for key,values in sections.items()},flush=True)

if __name__=="__main__":
    scan()


def spans(block, point):
    i,j=block["axes"]
    x,y=point[i],point[j]
    ring=block["points"]
    return sum((a[1]>y)!=(b[1]>y) and x<(b[0]-a[0])*(y-a[1])/(b[1]-a[1])+a[0]
               for a,b in zip(ring,ring[1:]+ring[:1]))%2==1


def scan_outflows():
    geometry=HERE/"native-c"/"geometry"
    mesh=decode_geometry(geometry/"export"/(SLUG+".10d"))
    records={}
    for target,x,y,z in (("lvot",.013,.023,.016),("rvot",-.018,.027,.026)):
        matches=[]
        for yaw,pitch,shift in product(range(0,360,20),range(-60,61,20),(-.004,0,.004)):
            a,b=math.radians(yaw),math.radians(pitch)
            n=(math.cos(b)*math.cos(a),math.sin(b),math.cos(b)*math.sin(a))
            if n[1]<-1e-7 or (abs(n[1])<1e-7 and n[2]<-1e-7):
                continue
            offset=sum(n_i*p_i for n_i,p_i in zip(n,(x,y,z)))+shift
            plane=normal(*n,-offset)
            point=[v+shift*u for v,u in zip((x,y,z),n)]
            try:
                rows=section_contours(mesh,plane,True)
            except (KeyError,ValueError):
                continue
            inner=[row for row in rows if row["enclosedPositiveContour"]]
            if len(inner)==1 and spans(inner[0],point):
                trace=inner[0]
                # The exact subvalvular landmark lies in the closed sectional loop.
                trace.pop("points")
                matches.append({"plane":plane,"subvalvularCenterM":point,"loop":trace})
        records[target]=sorted(matches,key=lambda row:row["loop"]["areaM2"],reverse=True)
    save(geometry/"subvalvular-scans.json",records)
    print({k:len(v) for k,v in records.items()},flush=True)


def branch_limit(row, scope):
    i,j=row["axes"]
    pivot=next(k for k in range(3) if k not in row["axes"])
    minimum=math.inf
    for u,v in row["points"]:
        p=[0.,0.,0.]
        p[i],p[j]=u,v
        p[pivot]=-(row["plane"][3]+row["plane"][i]*u+row["plane"][j]*v)/row["plane"][pivot]
        y,z=p[1],p[2]
        if y>={"lvot":.025,"rvot":.026}[scope]:
            minimum=min(minimum,z)
    return minimum


def qualify_outflows():
    import json
    geometry=HERE/"native-c"/"geometry"
    mesh=decode_geometry(geometry/"export"/(SLUG+".10d"))
    prior=json.loads((geometry/"subvalvular-scans.json").read_bytes())
    results={}
    for scope in ("lvot","rvot"):
        rows=[]
        for item in prior[scope]:
            points=examine_with_points(mesh,item["plane"])
            if len(points)!=1:
                continue
            minimum=branch_limit({**points[0],"plane":item["plane"]},scope)
            rows.append({**item,"superiorMinimumAnteriorCoordinateM":minimum,
                         "isolatesOutflowAboveTransition":minimum>{"lvot":0.001,"rvot":0.010}[scope]})
        results[scope]=rows
    save(geometry/"qualified-outflow-candidates.json",results)
    print({k:[(r["plane"],round(r["loop"]["areaM2"]*1000000),round(r["superiorMinimumAnteriorCoordinateM"]*1000,2))
              for r in v if r["isolatesOutflowAboveTransition"]] for k,v in results.items()},flush=True)


def examine_with_points(mesh,plane):
    return [row for row in section_contours(mesh,plane,True) if row["enclosedPositiveContour"]]


def scan_true_atria():
    geometry=HERE/"native-c"/"geometry"
    mesh=decode_geometry(geometry/"export"/(SLUG+".10d"))
    results=[]
    for slope,x,k in product((.85,1.1,1.35,1.6,1.85,2.1,2.35,2.6),(-.15,0,.15),(.061,.067,.073,.079,.085,.091)):
        plane=normal(x,1.,-slope,-k)
        try:
            rows=section_contours(mesh,plane,True)
        except (KeyError,ValueError):
            continue
        inner=[r for r in rows if r["enclosedPositiveContour"]]
        if len(inner)!=2 or sorted(category(row,plane) for row in inner)!=["la","ra"]:
            continue
        limits=[]
        for row in inner:
            i,j=row["axes"]
            pivot=next(q for q in range(3) if q not in row["axes"])
            coords=[]
            for u,v in row["points"]:
                p=[0.,0.,0.]
                p[i],p[j]=u,v
                p[pivot]=-(plane[3]+plane[i]*u+plane[j]*v)/plane[pivot]
                coords.append(p)
            row.pop("points")
            limits.append([min(p[1] for p in coords),max(p[1] for p in coords),max(p[2] for p in coords)])
        if min(l[0] for l in limits)<.018 or max(l[2] for l in limits)>.006:
            continue
        results.append({"plane":plane,"types":["la","ra"],"loops":inner,"limitsYMinYMaxZMaxM":limits})
    results.sort(key=lambda row:sum(r["areaM2"] for r in row["loops"]),reverse=True)
    save(geometry/"true-atrial-scans.json",{"atrial":results})
    print("atrial-only candidates",len(results),[(r["plane"], r["limitsYMinYMaxZMaxM"]) for r in results[:3]],flush=True)


def right_atrial_control():
    geometry=HERE/"native-c"/"geometry"
    mesh=decode_geometry(geometry/"export"/(SLUG+".10d"))
    results=[]
    for declination,azimuth,offset in product((10,25,40,55,70),(130,155,180,205,230),(-.004,0,.005,.010)):
        a,b=math.radians(azimuth),math.radians(declination)
        n=(math.cos(a)*math.cos(b),math.sin(b), math.sin(a)*math.cos(b))
        witness=(-.035,.038,-.013)
        plane=normal(*n,-sum(a*b for a,b in zip(witness,n))-offset)
        try:
            rows=section_contours(mesh,plane,True)
        except (KeyError,ValueError):
            continue
        enclosed=[row for row in rows if row["enclosedPositiveContour"]]
        if len(enclosed)!=1 or category(enclosed[0],plane)!="ra":
            continue
        row=enclosed[0]
        x,y,z=row["axes"]+[next(i for i in range(3) if i not in row["axes"])]
        vals=[]
        for u,v in row["points"]:
            w=-(plane[3]+plane[x]*u+plane[y]*v)/plane[z]
            point=dict(zip([x,y,z],[u,v,w]))
            vals.append((point[0],point[1],point[2]))
        bounds=[list(f(p[i] for p in vals) for i in range(3)) for f in (min,max)]
        if bounds[0][1]<.018 or bounds[1][0]>-.004:
            continue
        row.pop("points")
        results.append({"plane":plane,"geometryBoundsXYZM":bounds,"loops":[row]})
    results.sort(key=lambda r:r["loops"][0]["areaM2"],reverse=True)
    save(geometry/"right-atrial-scans.json",{"atrial":results})
    print("true right atrial candidates",len(results),flush=True)


def atrial_wall_clearance():
    import sys
    from math import hypot
    geometry=HERE/(sys.argv[2] if len(sys.argv)>2 else "native-f")/"geometry"
    mesh=decode_geometry(geometry/"export"/(SLUG+".10d"))
    records={}
    for y in (.0191,.0251,.0301,.0351,.0401,.0451,.0501,.0551,.0601,.0621,.0651):
        rows=section_contours(mesh,[0.,1.,0.,-y],True)
        outer=[r for r in rows if not r["enclosedPositiveContour"]]
        cavity=[r for r in rows if r["enclosedPositiveContour"] and sum(r["boundsM"][n][0] for n in (0,1))<0
                and sum(r["boundsM"][n][1] for n in (0,1))<.014]
        if not cavity or not outer:
            records[str(y)]={"matched":False,"contours":len(rows)}
            continue
        wall=outer[0]["points"]
        inner=cavity[0]["points"]
        distance=math.inf
        witness=[]
        for px,pz in inner:
            for (ax,az),(bx,bz) in zip(wall,wall[1:]+wall[:1]):
                dx,dz=bx-ax,bz-az
                f=min(1,max(0,((px-ax)*dx+(pz-az)*dz)/(dx*dx+dz*dz)))
                here=hypot(px-ax-f*dx,pz-az-f*dz)
                if here<distance:
                    distance=here
                    witness=[(px,y,pz),(ax+f*dx,y,az+f*dz)]
        records[str(y)]={"matched":True,"nearestSectionWallM":distance,"witnessPointsM":witness}
    save(geometry/"right-atrial-free-wall-clearance.json",records)
    print(records,flush=True)


def ring_crossings(p,q):
    def cross(a,b,c):
        return (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])
    pairs=[(a,b) for a,b in zip(q,q[1:]+q[:1])]
    crossings=[]
    for a,b in zip(p,p[1:]+p[:1]):
        min_x,max_x=sorted((a[0],b[0]))
        min_z,max_z=sorted((a[1],b[1]))
        for c,d in pairs:
            if min(c[0],d[0])>max_x or max(c[0],d[0])<min_x or min(c[1],d[1])>max_z or max(c[1],d[1])<min_z:
                continue
            if cross(a,b,c)*cross(a,b,d)<0 and cross(c,d,a)*cross(c,d,b)<0:
                crossings.append((a,b,c,d))
    return crossings


def surface_intersection_screen():
    import sys
    folder=HERE/(sys.argv[2] if len(sys.argv)>2 else "native-c")/"geometry"
    mesh=decode_geometry(folder/"export"/(SLUG+".10d"))
    records={}
    for i in range(-36,45):
        y=.002*i+.00036
        rows=section_contours(mesh,[0.,1.,0.,-y],True)
        findings=[]
        for j,a in enumerate(rows):
            for k,b in enumerate(rows[j+1:],start=j+1):
                hits=ring_crossings(a["points"],b["points"])
                if hits:
                    findings.append({"loops":[j,k],"intersectionsXZ":hits})
            # Closed simple branch rings should have no segment self-crossings.
            self_hits=ring_crossings(a["points"],a["points"])
            if self_hits:
                findings.append({"loop":j,"selfIntersectionsXZ":self_hits})
        if findings:
            records[str(y)]=findings
    save(folder/"surface-intersections.json",{"crossingStations":records})
    print("crossing stations",list(records),flush=True)


def surface_pair_screen():
    from collections import defaultdict
    import sys
    folder=HERE/(sys.argv[2] if len(sys.argv)>2 else "native-e")/"geometry"
    points,faces=decode_geometry(folder/"export"/(SLUG+".10d"))
    size=.005
    data=[]
    bins=defaultdict(list)

    def subtract(a,b):
        return tuple(x-y for x,y in zip(a,b))

    def cross(a,b):
        return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])

    def dot(a,b):
        return sum(x*y for x,y in zip(a,b))

    def pierces(p,q,t):
        a,e1,e2=t
        ray=subtract(q,p)
        normal=cross(ray,e2)
        denom=dot(e1,normal)
        if abs(denom)<1e-14:
            return False
        d=subtract(p,a)
        u=dot(d,normal)/denom
        if not -1e-7<=u<=1+1e-7:
            return False
        e=cross(d,e1)
        v=dot(ray,e)/denom
        s=dot(e2,e)/denom
        return -1e-7<=v and u+v<=1+1e-7 and 1e-7<s<1-1e-7

    results=[]
    candidate_pairs=0
    for key,tri in enumerate(faces):
        vertices=tuple(points[i] for i in tri)
        minimum=tuple(min(v[i] for v in vertices) for i in range(3))
        maximum=tuple(max(v[i] for v in vertices) for i in range(3))
        local_bins=list(product(*(range(math.floor(first/size),math.floor(last/size)+1) for first,last in zip(minimum,maximum))))
        found=set(i for bin in local_bins for i in bins[bin])
        v,u,w=vertices
        shape=(v,subtract(u,v),subtract(w,v))
        face_set=set(tri)
        for i in found:
            past,rest,lower,upper,record=data[i]
            if face_set & past or any(a>d or c>b for a,b,c,d in zip(minimum,maximum,lower,upper)):
                continue
            candidate_pairs+=1
            if (any(pierces(p,q,record) for p,q in zip(vertices,vertices[1:]+vertices[:1]))
                or any(pierces(p,q,shape) for p,q in zip(rest,rest[1:]+rest[:1]))):
                results.append({"triangles":[i,key],"triangleVertices":[rest,vertices]})
        data.append((face_set,vertices,minimum,maximum,shape))
        for bin in local_bins:
            bins[bin].append(key)
    save(folder/"triangle-crossings.json",{"sizeM":size,"triangleCount":len(faces),"testedPairs":candidate_pairs,
                                           "nonAdjacentCrossings":results,
                                           "method":"Binned 3D nonadjacent edge-triangle piercing with AABB overlap and barycentric segment bounds."})
    print("3D crossings",len(results),"candidate pairs",candidate_pairs,flush=True)


def annular_metrology():
    import sys
    attempt=sys.argv[2] if len(sys.argv)>2 else "native-f"
    folder=HERE/attempt/"geometry"
    mesh=decode_geometry(folder/"export"/(SLUG+".10d"))
    annuli={
        "mitral":((.0152,.0175,.0202,.0265,.0325),1,-1),
        "tricuspid":((.0162,.0185,.0212,.0275,.0325),-1,-1),
        "aortic":((.0172,.0225,.0262,.0315,.0352),1,1),
        "pulmonary":((.0192,.0255,.0302,.0355,.0382),-1,1),
    }
    results={}
    for name,(ys,side,direction) in annuli.items():
        records=[]
        for y in ys:
            sections=section_contours(mesh,[0.,1.,0.,-y])
            matches=[s for s in sections if s["enclosedPositiveContour"]
                     and side*sum(p[0] for p in s["boundsM"])>0
                     and direction*sum(p[1] for p in s["boundsM"])>0]
            if len(matches)==1:
                records.append({"superiorYM":y,**matches[0]})
        results[name]=records
    save(folder/"annulus-profile-clearances.json",{"annuli":results})
    print({key:[(r["superiorYM"],round(r["areaM2"]*1e6)) for r in value] for key,value in results.items()},flush=True)
