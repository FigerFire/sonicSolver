import numpy as np, shutil, json,subprocess,sys
from pathlib import Path
base=Path('../IBM/impellerWall')
exe=Path('../../build/sonicSolver').resolve()
def shape(name):
    faces=[]
    def quad(a,b,c,d): faces.extend([(a,b,c),(a,c,d)])
    if name=='sheet':
        quad((-2,-2,0),(2,-2,0),(2,2,0),(-2,2,0))
    elif name=='sphere':
        def split(a,b,c,n):
            if n==0:
                faces.append((a,b,c));return
            ab,bc,ca=[(x+y)/np.linalg.norm(x+y) for x,y in [(a,b),(b,c),(c,a)]]
            for t in [(a,ab,ca),(ab,b,bc),(ca,bc,c),(ab,bc,ca)]:split(*t,n-1)
        for i in [-1,1]:
            for j in [-1,1]:
                for k in [-1,1]:
                    a,b,c=np.diag([i,j,k]).astype(float)
                    split(a,b if i*j*k>0 else c,c if i*j*k>0 else b,2)
        faces=np.array(faces)*1.8
    else:
        if name=='box': ring=[(-2,-1.7),(2,-1.7),(2,1.7),(-2,1.7)]
        if name=='cylinder':ring=[(1.8*np.cos(a),1.8*np.sin(a)) for a in np.arange(20)*np.pi/10]
        if name=='wing':
            ring=[(3*x,s*.72*(1-x*x)) for s in [-1,1] for x in np.linspace(s,-s,11)[:-1]]
        z=np.linspace(-1.9,1.9,2 if name=='box' else 5)
        for k,a in enumerate(ring):
            b=ring[(k+1)%len(ring)]
            for l,h in zip(z,z[1:]):quad((*a,l),(*b,l),(*b,h),(*a,h))
            faces.extend([((0,0,z[0]),(*b,z[0]),(*a,z[0])),((0,0,z[-1]),(*a,z[-1]),(*b,z[-1]))])
    return np.array(faces)+[.23,.19,.31]
def run(name):
    c=Path(sys.argv[1])/name
    c.mkdir(parents=True)
    for folder in ['models','fields','solvers']:shutil.copytree(base/folder,c/folder)
    (c/'mesh/geometry').mkdir(parents=True)
    shutil.copy(base/'mesh/mesh.yaml',c/'mesh')
    def rewrite(path):
        dest=c/path.replace('impeller',name)
        dest.write_text((base/path).read_text().replace('impellerWall',name).replace('impeller',name).replace('CENTRAL2','CENTRAL6').replace('endStep: 3','endStep: 1'))
    for f in ['case.yaml','models/models.yaml','models/impeller.yaml','solvers/runtime.yaml','solvers/numerics.yaml']:rewrite(f)
    (c/'models/impeller.yaml').unlink()
    with (c/'solvers/solvers.yaml').open('a') as registry:
        print('wallDistance: {type: wallDistance, file: solvers/wallDistance.yaml}',file=registry)
    (c/'solvers/wallDistance.yaml').write_text('''SonicFile: {object: solver, type: wallDistance}
method: fastSweeping
sources: [immersedWalls]
fastSweeping: {exactBand: 3, tolerance: 1e-10, maxIterations: 64}
''')
    surface='sheet' if name=='sheet' else 'closed'
    (c/'models/IBM.yaml').write_text(f'''SonicFile: {{object: models, type: IBM}}
IBM:
  enabled: true
  type: ghost
  wallClosure: stationaryNoSlipAdiabatic
  boundaryReconstruction: {{method: ViscousCompatibility, order: 1, surface: {surface}}}
  geometryFiles: [mesh/geometry/{name}.stl]
''')
    mesh=json.loads((base/'mesh/generation.yaml').read_text())
    mesh['vertices']=[[7 if x>0 else -7,7 if y>.3 else -7,7 if z>0 else -7] for x,y,z in mesh['vertices']]
    mesh['blocks'][0]['cells']=[14]*3
    (c/'mesh/generation.yaml').write_text(json.dumps(mesh))
    with (c/f'mesh/geometry/{name}.stl').open('w') as f:
        print('solid body',file=f)
        for a,b,d in shape(name):
            n=np.cross(b-a,d-a)
            print('facet normal',*list(n/np.linalg.norm(n)),file=f)
            print('outer loop',file=f)
            for x in [a,b,d]: print('vertex',*list(x),file=f)
            print('endloop\nendfacet',file=f)
        print('endsolid body',file=f)
    for args in [['createMesh','mesh/generation.yaml','mesh/mesh.sfm'],['run','.']]:
        with (c/(args[0]+'.log')).open('w') as log:
            if subprocess.call([exe,*args],cwd=c,stdout=log,stderr=subprocess.STDOUT):break
for name in sys.argv[2:]:run(name)
