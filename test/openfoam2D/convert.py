"""Rebuild three native IBM inputs from the supplied single-layer OpenFOAM meshes."""
from pathlib import Path
import math, json, re, struct, sys
root=Path(__file__).resolve().parent
def readmesh(src):
    mesh=src/'constant/polyMesh'
    def read(name):
        data=(mesh/name).read_bytes()
        m=re.search(rb'\n(\d+)\s*\(',data)
        return int(m[1]), data[m.end():], b'binary;' in data[:m.start()]
    n,data,binary=read('points')
    if binary:
        pts=list(struct.iter_unpack('<ddd',data[:24*n]))
    else:
        pts=[tuple(map(float,s.split())) for s in re.findall(rb'\(([^()]+)\)',data)[:n]]
    n,data,binary=read('faces')
    if binary:
        off=struct.unpack_from('<%di'%n,data)
        m=re.match(rb'\)\s*(\d+)\s*\(',data[4*n:])
        assert int(m[1])==off[-1]
        ids=struct.unpack_from('<%di'%off[-1],data,4*n+m.end())
        faces=[ids[a:b] for a,b in zip(off,off[1:])]
    else:
        faces=[tuple(map(int,s.split())) for s in re.findall(rb'\d+\s*\(([^()]+)\)',data)[:n]]
        assert len(faces)==n
    patches={}
    for name,body in re.findall(r'(\w+)\s*\{([^{}]*)\}',(mesh/'boundary').read_text()):
        if 'startFace' not in body:continue
        start,count=[int(re.search(key+r'\s+(\d+)',body)[1]) for key in ('startFace','nFaces')]
        if count and 'empty;' not in body:
            patches[name]=[[pts[i] for i in f] for f in faces[start:start+count]]
    return patches
def loops(wall):
    adj={}
    for f in wall:
        a,b=set(p[:2] for p in f)
        adj.setdefault(a,[]).append(b)
        adj.setdefault(b,[]).append(a)
    out=[]
    while adj:
        a=min(adj)
        loop=[]
        while a in adj:
            b,c=adj.pop(a)
            nxt=c if loop and loop[-1]==b else b
            loop.append(a)
            a=nxt
        assert a==loop[0]
        if sum(x*v-y*u for (x,y),(u,v) in zip(loop,loop[1:]+loop[:1]))<0:loop.reverse()
        out.append(loop)
    return out
def bounds(points):
    return [(min(a),max(a)) for a in zip(*points)]
def cross(a,b,c):
    return (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])
def caps(profile):
    p=profile[:]
    while len(p)>2:
        for i,b in enumerate(p):
            a,c=p[i-1],p[(i+1)%len(p)]
            if cross(a,b,c)<=0:continue
            if any(min(cross(a,b,q),cross(b,c,q),cross(c,a,q))>=0
                   for q in p if q not in (a,b,c)):continue
            yield a,b,c
            p.pop(i)
            break
        else:raise ValueError('Cannot triangulate contour')
def extrude(path,profiles,h):
    with path.open('w') as f:
        def triangle(a,b,c):
            n=[cross(a[i:]+a[:i],b[i:]+b[:i],c[i:]+c[:i]) for i in [1,2,0]]
            print('facet normal',*(x/math.hypot(*n) for x in n),file=f)
            print('outer loop',file=f)
            for q in (a,b,c):print('vertex',*q,file=f)
            print('endloop\nendfacet',file=f)
        print('solid profiles',file=f)
        for p in profiles:
            for a,b in zip(p,p[1:]+p[:1]):
                triangle((*a,-h),(*b,-h),(*b,h))
                triangle((*a,-h),(*b,h),(*a,h))
            for a,b,c in caps(p):
                triangle((*a,h),(*b,h),(*c,h))
                triangle((*c,-h),(*b,-h),(*a,-h))
        print('endsolid profiles',file=f)

base=root.parent/'IBM/cylinderFlowSSTGhost'
def generate(source,name,U,P,T,k,w,cp,mu,pr,pitch,box,cells,dt,end):
    src=root.parent.parent/'library/cases'/source
    patch=readmesh(src)
    profiles=loops(patch['BLADE' if pitch else 'wing'])
    assert len(profiles)==(1 if pitch else 3)
    case=root/name
    if '--boundaries-only' not in sys.argv:
        case.mkdir()
    elif not case.is_dir():
        raise FileNotFoundError(case)
    def write(path,s):
        (case/path).write_text(s)
    def copy(path,**changes):
        s=(base/path).read_text()
        for a,b in changes.items():s=s.replace(a,b)
        write(path,s)
    R=8314.46261815324/28.9
    if "--boundaries-only" not in sys.argv:
        for folder in ('solvers','models','fields','mesh/geometry','result'):
            (case/folder).mkdir(parents=True)
        write('profiles.json',json.dumps(dict(source=source,pitch=pitch,profiles=profiles),indent=1))
        if pitch:
            profiles=[[(x,y+j*pitch) for x,y in profiles[0]] for j in (-1,0,1)]
        x,X,y,Y=box
        h=(X-x)/cells[0]
        extrude(case/'mesh/geometry/profiles.stl',profiles,4*h)
        mesh=json.loads((root.parent/'IBM/impellerWall/mesh/generation.yaml').read_text())
        mesh['vertices']=[[a,b,z] for z in (0,h) for a,b in [(x,y),(X,y),(X,Y),(x,Y)]]
        mesh['blocks'][0].update(cells=[*cells,1],grading=[1,1,1])
        mesh['patches'][2:3]=[dict(name=n,faces=[face]) for n,face in zip(('Bottom','Top'),mesh['patches'][2]['faces'])]
        write('mesh/generation.yaml',json.dumps(mesh,indent=2))
        copy('mesh/mesh.yaml')
        copy('case.yaml',cylinderFlowSSTGhost=name)
        for path in (base/'solvers').glob('*.yaml'):
            if not path.name.startswith('.'):copy('solvers/'+path.name)
        copy('solvers/runtime.yaml',**{'cylinderFlowSSTGhost':name,'endTime: 0.02':f'endTime: {end}','0.00001':str(dt),'writeInterval: 0.01':f'writeInterval: {end/10}','CFL: 0.3':'CFL: 0.2'})
        copy('models/models.yaml',cylinder='profiles')
        write('models/profiles.yaml','SonicFile: {object: models, type: profiles}\nfile: mesh/geometry/profiles.stl\n')
        copy('models/IBM.yaml',**{'cylinder.STL':'profiles.stl'})
        copy('models/turbulence.yaml')
        copy('models/thermoDynamics.yaml',**{'gamma: 1.4':f'gamma: {cp/(cp-R)}','287.05':str(R),'1.7894e-05':str(mu),'0.72':str(pr)})
        write('fields/fields.yaml',re.sub(r'(?ms)^epsilon:.*?(?=^k:)','',(base/'fields/fields.yaml').read_text()))
    init='SonicFile: {object: fields, type: internalField}\n'
    bc='SonicFile: {object: fields, type: boundaries}\n'
    initial=dict(U=U,p=P,rho=P/(R*T),k=k,omega=w)
    inlet=initial.copy()
    if pitch:
        p0,t0,nx,ny={'subsonicCascade':(120000,304.975,.5,.86605),
                     'transonicCascade':(115000,296.17,.574648212,.8184)}[name]
        speed=math.hypot(*U)
        if name=="transonicCascade":inlet["k"]=1.5*(.05*speed)**2
        tin=t0-speed**2/(2*cp)
        pin=p0*(tin/t0)**(cp/R)
        scale=speed/math.hypot(nx,ny)
        inlet.update(U=[nx*scale,ny*scale,0],p=pin,rho=pin/(R*tin))
        print(name,inlet,tin)
    for key,v in initial.items():
        init+=f'{key}:\n  uniform: {v}\n'
        fixed=f'fixedValue: {inlet[key]}'
        bottom,top=(fixed,'zeroGradient') if pitch else ('symmetry','symmetry')
        right=f'fixedValue: {P}' if pitch and key=='p' else 'zeroGradient'
        bc+=f'{key}:\n  Left: {fixed}\n  Right: {right}\n  Bottom: {bottom}\n  Top: {top}\n  frontBack: empty\n'
    if '--boundaries-only' not in sys.argv:write('fields/internalField.yaml',init)
    write('fields/boundaries.yaml',bc)
    print(name,[len(p) for p in profiles],box,cells)

if __name__ == '__main__':
    generate('亚音速三段翼外流场','threeElementWing',[125,0,0],101325,300,18.75,1000,1007,1.8e-5,.75,0,
             (-.35,1.15,-.45,.45),(600,360),1e-6,.01)
    generate('瞬态亚音速二维叶栅','subsonicCascade',[90,159.35,0],100000,288.15,4,5000,1005,1.82e-5,.71,.0588,
             (-.113840216,.2452341273,-.17,.17),(450,426),5e-8,.0025)
    generate('稳态跨音速二维叶栅','transonicCascade',[82,97,0],100000,288.15,121,12240,1004,
             1.512e-6*math.sqrt(288.15)/(1+120/288.15),.75,.0403,
             (1.05931165,1.363004972,-.102,.086),(506,314),2e-7,.005)
