# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
from pathlib import Path
p=Path(__file__).with_name("author.py")
s=p.read_text(encoding="utf8")
s=s.replace("            r+=pad+right_auricular_wall-groove","""            left_roof=.15*math.exp(-.5*(distance(5.54)/.55)**2)*math.exp(-.5*((y-.059)/.015)**2)
            r+=pad+right_auricular_wall+left_roof-groove""")
s=s.replace("OPENINGS[name]=(segments[-1],ostia[route][-1])","OPENINGS[name]=(segments,ostia[route][-1])")
a=s.index('            inner, (py,px,pz,rx,rz,_) = OPENINGS[name]')
b=s.index('    for part in ("apex_cap"',a)
s=s[:a]+'''            segments,(py,px,pz,rx,rz,_) = OPENINGS[name]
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
'''+s[b:]
a=s.index('def geometry(components=False):')
s=s[:a]+'''def sample_loft_stations(rings, samples=3):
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


'''+s[a:]
p.write_text(s,encoding="utf8")
