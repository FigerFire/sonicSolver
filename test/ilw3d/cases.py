"""Generate isolated solver inputs under test/ilw3d, never overwrite a run."""
import math
import os
import hashlib
import json
from pathlib import Path
import re
import shutil
import subprocess
import sys

assert Path.cwd()==Path(__file__).resolve().parent
sys.path.insert(0, str(Path('../characteristic').resolve()))
import cases as channel

exe = Path('../../build/sonicSolver').resolve()
R = 287.697668448209
cp = 1007.
gamma = cp / (cp - R)

def copy_case(source, dest):
    shutil.copytree(source, dest, ignore=shutil.ignore_patterns(
        '._*', 'result', '*.log', '*.txt', '*.vts', '*.vtm', '*.sfm'))
    (dest/'result').mkdir()

def replace(d, file, before, after):
    path = d/file
    s = path.read_text()
    assert before in s, (file,before)
    path.write_text(s.replace(before,after))

def run(d, failure=None):
    if not (d/'mesh/mesh.sfm').exists():
        channel.create_mesh(d)
    env=dict(os.environ,SF_HIGH_ORDER_TRACE="1",SF_HIGH_ORDER_TRACE_STEP="0")
    if d.name in ('ductEuler','ductMean','ductSSP','ductReverse'):
        checkpoint=d/'result/checkpoints'
        checkpoint.mkdir()
        env['SF_HIGH_ORDER_CHECKPOINT_DIR']=str(checkpoint.resolve())
    if '--no-trace' in sys.argv:
        env.pop('SF_HIGH_ORDER_TRACE')
        env.pop('SF_HIGH_ORDER_CHECKPOINT_DIR',None)
    with (d/'run.log').open('w') as log:
        proc = subprocess.run([exe, d], stdout=log, stderr=subprocess.STDOUT,env=env)
    print(d,proc.returncode,flush=True)
    if failure:
        assert proc.returncode != 0 and failure in (d/'run.log').read_text(), d
        assert not list((d/'result').glob('*.pvd'))
    else:
        proc.check_returncode()

def add_mean(d, speed, tau, target=100000):
    before=f'referenceNormalVelocity: {speed}' + '}'
    replace(d,'fields/boundaries.yaml',before,
            before[:-1]+f', meanPressure: {target}, relaxationTime: {tau}' + '}')

def passage(root,name):
    sub='subsonic' in name
    template='subsonicCascade' if sub else 'transonicCascade'
    d=root/name
    source='../periodic' if name.startswith('original') else '../characteristic'
    copy_case(Path(source)/template,d)
    if name.startswith('mean'):
        if not sub:
            replace(d,'fields/boundaries.yaml','type: staticPressureOutlet, pressure: 100000',
                    'type: nonReflectingOutlet, referenceTemperature: 288.15, referenceNormalVelocity: 82')
        add_mean(d,90 if sub else 82,.0014 if sub else .0012)
    if "ILW" in name: ilw(d,5)
    run(d)

def ilw(d,order):
    replace(d,'solvers/numerics.yaml','boundaryReconstruction: {method: Linear}',
            '''boundaryReconstruction:
  method: Linear
  patches:
    Left: {method: ILW, order: %d}
    Right: {method: ILW, order: %d}''' % (order,order))

def acoustic(root,name):
    d=root/name
    channel.root=root
    channel.channel(name,300,True)
    if name not in ('static','outgoing'):
        replace(d,'fields/boundaries.yaml','type: staticPressureOutlet, pressure: 100000',
                'type: nonReflectingOutlet, referenceTemperature: 300, referenceNormalVelocity: 40')
        if name.startswith('bias') or name=='limit':
            # Initial mean pressure is 1 kPa above target. Temperature & speed unchanged.
            p=101000
            t0=300+40**2/(2*cp)
            replace(d,'fields/boundaries.yaml','100929.97144819524',str(p*(t0/300)**(cp/R)))
            (d/'fields/internalField.yaml').write_text(f'''SonicFile: {{object: fields, type: internalField}}
U: {{uniform: [40, 0, 0]}}
p: {{uniform: {p}}}
rho: {{uniform: {p/(R*300)}}}
''')
            replace(d,'solvers/runtime.yaml','endStep: 560','endStep: 3' if name=='limit' else 'endStep: 160')
            replace(d,'solvers/runtime.yaml','writeInterval: 40','writeInterval: 1' if name=='limit' else 'writeInterval: 8')
            if name!='biasFree':
                add_mean(d,40,1.e-6 if name=='limit' else 1.5e-4)
        elif name!='outgoingILW':
            add_mean(d,40,.005)
        if name.endswith('ILW'):
            ilw(d,5)
    run(d)

def duct(root,name):
    d=root/name
    copy_case(Path('../periodic/uniform'),d)
    for file in ('solvers/runtime.yaml','case.yaml'):
        replace(d,file,'uniform',name)
    replace(d,'solvers/runtime.yaml','endStep: 3','endStep: 6')
    replace(d,'solvers/numerics.yaml','CENTRAL2','CENTRAL6')
    nz=5 if name=='badTangent' else 10
    nx=10 if name=='badNormal' else 24
    ny=12
    reverse=name=='ductReverse'
    u=-40 if reverse else 40
    order={'ductThree':3,'ductSeven':7,'ductNine':9}.get(name,5)
    if name in ('ductEuler','ductSSP'):
        replace(d,'solvers/numerics.yaml','classicalRK4','forwardEuler' if name=='ductEuler' else 'SSPRK3')
    ilw(d,order)
    path=d/'mesh/generation.yaml'
    mesh=json.loads(path.read_text())
    mesh['nGhost']=max(3,(order+1)//2)
    rotation={'ductY':1,'ductZ':2}.get(name,0)
    def rotate(v): return v[-rotation:]+v[:-rotation]
    vertices=[[x,y,z] for z in [0,.16] for x,y in [(0,0),(.48,0),(.48,.16),(0,.16)]]
    span=rotate([.48,.16,.16])
    mesh['vertices']=[[h if a else 0 for h,a in zip(span,p)] for p in vertices]
    vertex_ids=[mesh['vertices'].index(rotate(p)) for p in vertices]
    for patch in mesh['patches']:
        patch['faces']=[[vertex_ids[i] for i in face] for face in patch['faces']]
    sizes=rotate([nx,ny,nz])
    mesh['blocks'][0]['cells']=sizes
    path.write_text(json.dumps(mesh,indent=2))
    replace(d,'mesh/mesh.yaml','length: 1.0','length: 0.16')
    replace(d,'mesh/mesh.yaml','axis: y','axis: '+'yzx'[rotation])
    if name=='badSource':
        with (d/'models/models.yaml').open('a') as f:
            print('gravity: {type: gravity, file: models/gravity.yaml}',file=f)
        (d/'models/gravity.yaml').write_text('SonicFile: {object: models, type: gravity}\nvalue: [9.8, 0, 0]\n')
    def index(i,j,k):
        x,y,z=rotate([i,j,k])
        return (z*(sizes[1]+1)+y)*(sizes[0]+1)+x
    channel.create_mesh(d)
    states={'U':[rotate([u,0,0])],'p':[100000.],'rho':[1e5/(R*300)]}
    with (d/'mesh/mesh.sfm').open('a') as f:
        for k in range(nz+1):
            for j in range(ny+1):
                ids=[index(i,j,k) for i in range(nx+1)]
                print(f'line{k*(ny+1)+j} {len(ids)}',file=f)
                print(*ids,file=f)
                y,z=2*math.pi*(j%ny)/ny,math.pi*k/nz
                sy,cy,sz,cz=math.sin(y),math.cos(y),math.sin(z),math.cos(z)
                p=100300+30*sy*cz+150*cy+200*math.cos(2*z)
                states['p'].append(p)
                states['rho'].append(p/(R*(300+.1*cy*cz)))
                states['U'].append(rotate([u*(1+.01*sy*cz),1.2*cy*cz,.7*sy*sz]))
    with (d/'fields/internalField.yaml').open('w') as f:
        print('SonicFile: {object: fields, type: internalField}',file=f)
        for key,vals in states.items():
            print(f'{key}:\n  default: {vals[0]}',file=f)
            for i,value in enumerate(vals[1:]):print(f'  line{i}: {value}',file=f)
    inlet='type: totalInlet, totalPressure: 100929.97144819524, totalTemperature: 300.79443892750743, direction: '+str(rotate([-1 if reverse else 1,0,0]))
    outlet='type: nonReflectingOutlet, referenceTemperature: 300, referenceNormalVelocity: 40'
    if name=='ductStatic': outlet='type: staticPressureOutlet, pressure: 100000'
    else: outlet+=', meanPressure: 100000, relaxationTime: 0.00015'
    if name=='badLaw': outlet='type: staticPressureOutlet, pressure: 100000, meanPressure: 100000, relaxationTime: 0.00015'
    if name=='badPair': outlet=outlet.split(', relaxationTime')[0]
    if name=='badTime': outlet=outlet.replace('0.00015','0')
    if name=='badEdge': inlet=inlet.replace('1, 0, 0','1, 0, 0.1')
    if name=='badDirection': inlet=inlet.replace('1, 0, 0','-1, 0, 0')
    if name=='badExit': outlet=outlet.replace('Velocity: 40','Velocity: 450')
    channel.coupled(d,*((outlet,inlet) if reverse else (inlet,outlet)))
    replace(d,'fields/boundaries.yaml','frontBack: empty','frontBack: symmetry')
    if name=='badConflict':replace(d,'fields/boundaries.yaml','U:\n  frontBack','U:\n  Left: zeroGradient\n  frontBack')
    if name=='badMethod':replace(d,'solvers/numerics.yaml','method: ILW, order: 5','method: ConstrainedTaylor, order: 5')
    run(d,{'badSource':'no unbound source terms','badTangent':'Insufficient independent tangential nodes','badMethod':'Linear or ILW','badLaw':'meanPressure',
           'badNormal':'insufficient real interior nodes','badEdge':'incompatible characteristic/symmetry edge',
           'badTime':'finite positive meanPressure','badPair':'requires meanPressure and relaxationTime together',
           'badExit':'reference outlet must be subsonic','badConflict':'already supplies the coupled state',
           'badDirection':'direction must point inward'}.get(name))

if __name__=='__main__':
    root=Path(sys.argv[1])
    assert root.parent==Path('.') and root.name not in ('','.','..')
    root.mkdir()
    print('sonicSolver SHA256',hashlib.sha256(exe.read_bytes()).hexdigest(),flush=True)
    for name in sys.argv[2:]:
        if name=='--no-trace': continue
        if name.endswith('Cascade'): passage(root,name)
        elif name.startswith(('duct','bad')): duct(root,name)
        else: acoustic(root,name)
