# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
from pathlib import Path

p=Path(__file__).with_name("author.py")
s=p.read_text(encoding="utf8")
start=s.index('    tunnel=cell(')
end=s.index('\n\ndef rig_source',start)
s=s[:start]+'''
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
'''+s[end:]
p.write_text(s,encoding="utf8")
