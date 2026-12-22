"""Generate isolated 3D viscous Ghost cases from the impeller's native registries."""
import hashlib
import os
import json
from pathlib import Path
import shutil
import subprocess
import sys
import time
import numpy as np

assert Path.cwd()==Path(__file__).resolve().parent
base=Path('../IBM/impellerWall')
exe=Path('../../build/sonicSolver').resolve()
centre=np.array([.23,.19,.31])
radius=1.6
half=np.array([7,8,7])

def triangles(sphere,levels):
    faces=[]
    if not sphere:
        a,b,c,d=[(x,.37,z) for x,z in [(-1.85,-1.85),(-1.85,1.85),(1.85,1.85),(1.85,-1.85)]]
        return np.array([[a,b,c],[a,c,d]])
    def split(a,b,c,level):
        if not level:
            faces.append((a,b,c))
            return
        ab,bc,ca=[(x+y)/np.linalg.norm(x+y) for x,y in [(a,b),(b,c),(c,a)]]
        for t in [(a,ab,ca),(ab,b,bc),(ca,bc,c),(ab,bc,ca)]:
            split(*t,level-1)
    for i in [-1,1]:
        for j in [-1,1]:
            for k in [-1,1]:
                a,b,c=np.diag([i,j,k]).astype(float)
                split(a,b if i*j*k>0 else c,c if i*j*k>0 else b,levels)
    return np.array(faces)*radius+centre

def open_duct(c):
    """Impulsive uniform stream. No node sets are appended to the generated mesh."""
    gamma,R,T,U,p=1.4,287.05,300.,8.,100300.
    cp=gamma*R/(gamma-1.)
    T0=T+U*U/(2*cp)
    p0=p*(T0/T)**(cp/R)
    (c/'fields/internalField.yaml').write_text(f'''SonicFile: {{object: fields, type: internalField}}
U: {{uniform: [{U}, 0, 0]}}
p: {{uniform: {p}}}
rho: {{uniform: {p/(R*T)}}}
''')
    (c/'fields/boundaries.yaml').write_text(f'''SonicFile: {{object: fields, type: boundaries}}
U:
  sideWalls: symmetry
  frontBack: symmetry
rho:
  sideWalls: symmetry
  frontBack: symmetry
p:
  Left: {{type: totalInlet, totalPressure: {p0}, totalTemperature: {T0}, direction: [1, 0, 0]}}
  Right: {{type: nonReflectingOutlet, referenceTemperature: 300, referenceNormalVelocity: 8, meanPressure: 100000, relaxationTime: 0.00015}}
  sideWalls: symmetry
  frontBack: symmetry
''')
    path=c/'solvers/numerics.yaml'
    path.write_text(path.read_text().replace('boundaryReconstruction: {method: Linear}', '''boundaryReconstruction:
  method: Linear
  patches:
    Left: {method: ILW, order: 5}
    Right: {method: ILW, order: 5}'''))

def run(name,root):
    sphere=name.startswith('sphere')
    duct=name in ('sphereDuct','sphereOccluded','sheetOccluded','sheetEdge')
    assert duct or name in ['sheet','sphere','sphereFine','sphereSparse','sheetClosed','sheetOrder','sheetThin','sheetCentral','sheetVariable']
    c=root/name
    (c/'mesh/geometry').mkdir(parents=True)
    (c/'result').mkdir()
    for folder in ['models','fields','solvers']:
        shutil.copytree(base/folder,c/folder,ignore=shutil.ignore_patterns('._*','impeller.yaml'))
    shutil.copy(base/'mesh/mesh.yaml',c/'mesh')
    def rewrite(path):
        dest=c/path.replace('impeller',name)
        dest.write_text((base/path).read_text().replace('impellerWall',name).replace('impeller',name)
                        .replace('CENTRAL2','CENTRAL6').replace('1e-8','1e-5'))
    for f in ['case.yaml','models/models.yaml','models/impeller.yaml','solvers/runtime.yaml','solvers/numerics.yaml']:
        rewrite(f)
    if name=='sheetCentral':
        path=c/'solvers/numerics.yaml'
        path.write_text(path.read_text().replace('CENTRAL6','CENTRAL2'))
    if name=='sheetVariable':
        path=c/'models/thermoDynamics.yaml'
        path.write_text(path.read_text().replace('transport: const','transport: sutherland')
                        .replace('mu: 1.7894e-05','As: 1.512e-6\n    Ts: 120'))
    with (c/'solvers/solvers.yaml').open('a') as registry:
        print('wallDistance: {type: wallDistance, file: solvers/wallDistance.yaml}',file=registry)
    (c/'solvers/wallDistance.yaml').write_text('''SonicFile: {object: solver, type: wallDistance}
method: fastSweeping
sources: [immersedWalls]
fastSweeping: {exactBand: 3, tolerance: 1e-10, maxIterations: 64}
''')
    surface='closed' if sphere or name=='sheetClosed' else 'sheet'
    order=6 if name=='sheetOrder' else 5
    (c/'models/IBM.yaml').write_text(f'''SonicFile: {{object: models, type: IBM}}
IBM:
  enabled: true
  type: ghost
  wallClosure: stationaryNoSlipAdiabatic
  boundaryReconstruction: {{method: ViscousCompatibility, order: {order}, surface: {surface}}}
  geometryFiles: [mesh/geometry/{name}.stl]
''')
    with (c/f'mesh/geometry/{name}.stl').open('w') as f:
        print('solid body',file=f)
        facets=triangles(sphere,{'sphereFine':4,'sphereSparse':1}.get(name,3))
        if name=='sheetOccluded':
            # The sheet cuts the normal between interior samples 8 and 9.
            facets=facets[:,:,[1,0,2]]-np.array([6.,0.,0.])
        elif name=='sheetEdge':
            # Parallel to every normal, across a tangential edge on the left end face.
            facets=facets-np.array([14.,0.,0.])
        for a,b,d in facets:
            n=np.cross(b-a,d-a)
            print('facet normal',*list(n/np.linalg.norm(n)),file=f)
            print('outer loop',file=f)
            for x in [a,b,d]: print('vertex',*list(x),file=f)
            print('endloop\nendfacet',file=f)
        print('endsolid body',file=f)
    mesh=json.loads((base/'mesh/generation.yaml').read_text())
    span=np.array([7,4,7]) if name=='sheetThin' else half
    if duct and name!='sphereOccluded': span=np.array([14,8,7])
    mesh['vertices']=[(span*np.sign(np.array(v)-[0,.3,0])).tolist() for v in mesh['vertices']]
    mesh['blocks'][0]['cells']=(span*2).tolist()
    (c/'mesh/generation.yaml').write_text(json.dumps(mesh,indent=2))
    with (c/'createMesh.log').open('w') as log:
        subprocess.run([exe,'createMesh','mesh/generation.yaml','mesh/mesh.sfm'],cwd=c,stdout=log,stderr=subprocess.STDOUT,check=True)
    sfm=c/'mesh/mesh.sfm'
    nx,ny,nz=span*2+1
    xyz=np.loadtxt(sfm,skiprows=4,max_rows=nx*ny*nz)
    if duct:
        open_duct(c)
    elif sphere:
        d=xyz-centre
        factor=.005*(1.-np.exp(-((np.sum(d*d,axis=1)-radius**2)/(2*radius))**4))
        velocity=np.cross([1.,-.6,.7],d)*factor[:,None]
    else:
        velocity=(xyz[:,1:2]-.37)*np.array([.015,0.,-.012])
    if not duct:
        with sfm.open('a') as f, (c/'fields/internalField.yaml').open('w') as field:
            print('SonicFile: {object: fields, type: internalField}\np: {uniform: 101325}\nrho: {uniform: 1.225}\nU:\n  default: [0,0,0]',file=field)
            for i,v in enumerate(velocity):
                print(f'node{i} 1\n{i}',file=f)
                print(f'  node{i}: {v.tolist()}',file=field)
    now=time.monotonic()
    with (c/'run.log').open('w') as log:
        rc=subprocess.call([exe,'run','.'],cwd=c,stdout=log,stderr=subprocess.STDOUT,
                           env=dict(os.environ,SF_HIGH_ORDER_TRACE='1',SF_HIGH_ORDER_TRACE_STEP='0'))
    print(c,rc,'seconds',time.monotonic()-now,flush=True)
    if name in ['sheet','sphere','sphereFine','sphereDuct']:
        assert rc==0
    else:
        log=(c/'run.log').read_text()
        reason={'sphereOccluded':'immersed wall obstructs characteristic support',
                'sheetOccluded':'wall cuts characteristic normal',
                'sheetEdge':'wall cuts characteristic tangent',
                'sheetCentral':'boundary requires active CENTRAL6 viscous diffusion',
                'sheetVariable':'constant transport','sheetThin':'Visible donor matrix: numerical rank','sheetClosed':'topology does not match',
                'sphereSparse':'needs 28 independent samples','sheetOrder':'explicit integer order in 1..5'}[name]
        if name in ('sheetOccluded','sheetEdge'):
            assert 'IBM solid cells (including exact wall nodes): 0' in log
        assert rc!=0 and reason in log and 'Step time:' not in log
        assert len(list((c/'result').glob('[!.]*.vts')))<=int(name=='sheetThin')
        print(log.splitlines()[-1],flush=True)

if __name__=='__main__':
    root=Path(sys.argv[1])
    assert root.parent==Path('.') and root.name not in ('','.','..')
    root.mkdir()
    print('sonicSolver SHA256',hashlib.sha256(exe.read_bytes()).hexdigest(),flush=True)
    for name in sys.argv[2:]:run(name,root)
