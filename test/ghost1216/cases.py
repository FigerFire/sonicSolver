"""Independent planar wall jobs only. Paths and outputs stay inside test/ghost1216."""
from pathlib import Path
import hashlib, os, re, shutil, subprocess, sys
base=Path.cwd()
assert base==Path(__file__).resolve().parent
exe=Path('../../build/sonicSolver')
seed=Path('../IBM/cylinderFlowViscousGhost')
out=Path(sys.argv[1])
assert len(out.parts)==1 and out.name not in ('.','..') and not out.exists()
out.mkdir()
print('CLI SHA256',hashlib.sha256(exe.read_bytes()).hexdigest(),flush=True)
cases={'rest':{},'shear':dict(shear=True),'noInitial':dict(shear=True,initial=False),
       'order0':dict(order=0,error='explicit integer order in 1..5'),
       'order6':dict(order=6,error='explicit integer order in 1..5'),
       'noOrder':dict(order=None,error='explicit integer order in 1..5'),
       'lowOrder':dict(flux=True,error='closed stencil'),
       'fluxMethod':dict(extra='nearWallFluxMethod: Rusanov',error='closed stencil'),
       'raySearch':dict(extra='normalSearch: {minLayers: 1}',error='normal-ray sampler'),
       'badSurface':dict(surface='auto',error='surface must be closed or sheet'),
       'central2':dict(diff='CENTRAL2',error='CENTRAL6'),
       'noRank':dict(y=17.35,error='Visible donor matrix'),
       'wrongTopology':dict(surface='sheet',error='requires open chains'),
       'incomplete':dict(missing=True,error='Incomplete triangular pair'),
       'fdWeno':dict(fd=True),
       'fdSW':dict(fd='StegerWarming',shear=True),
       'fdChar':dict(fd='characteristicStencilMax',shear=True),
       'state3':dict(method='WENO3',shear=True),
       'state7':dict(method='WENO7',shear=True),
       'teno':dict(method='TENO5',shear=True),
       'hot':dict(thermal='fixedValue',value=288.2),
       'gradient':dict(thermal='fixedGradient',value=0.01),
       'badTemp':dict(thermal='fixedValue',value=-1,error='invalid wall temperature'),
       'threeD':dict(three=True,error='requires two active Cartesian directions'),
       'fractional':dict(order=2.5,error='explicit integer order in 1..5')}
for n in range(1,5): cases[f'shear{n}']=dict(shear=True,order=n)
cases['shear1']['surface']=None  # Check that the input contract defaults to closed.
def make_case(c,order=5,y=4.35,shear=False,initial=True,flux=False,diff='CENTRAL6',
              surface='closed',missing=False,fd=False,three=False,error='',extra='',
              method='WENO5',thermal=None,value=None):
    c.mkdir()
    (c/'result').mkdir()
    (c/'mesh/geometry').mkdir(parents=True)
    for folder in ['models','fields','solvers']:
        (c/folder).mkdir()
        for f in (seed/folder).glob('*.yaml'):
            if not f.name.startswith('._') and f.name!='cylinder.yaml': shutil.copy2(f,c/folder/f.name)
    for rel in ['case.yaml','mesh/mesh.yaml','mesh/generation.yaml','mesh/mesh.sfm']:
        shutil.copy2(seed/rel,c/rel)
    def replace(name,a,b):
        path=c/name
        text=path.read_text()
        assert a in text,(name,a)
        path.write_text(text.replace(a,b))
    replace('case.yaml','cylinderFlowViscousGhost',c.name)
    replace('models/models.yaml','cylinder','plane')
    (c/'models/plane.yaml').write_text('SonicFile:\n  object: models\n  type: plane\nfile: mesh/geometry/plane.stl\n')
    replace('models/thermoDynamics.yaml','1.7894e-05','0.01')
    replace('models/IBM.yaml','cylinder.STL','plane.stl')
    option='' if order is None else ', order: '+str(order)
    if surface is not None: option+=', surface: '+surface
    replace('models/IBM.yaml','method: ConstrainedPolynomial','method: ViscousCompatibility'+option)
    if not flux: replace('models/IBM.yaml','  nearWallFlux: LowOrder\n','')
    if extra: replace('models/IBM.yaml','  geometryFiles:',f'  {extra}\n  geometryFiles:')
    # Only the planar top of this thick, closed body intersects the Cartesian patch.
    points=[(-16,-12),(116,-12),(116,y),(-16,y)]
    with (c/'mesh/geometry/plane.stl').open('w') as stream:
        print('solid plane',file=stream)
        for (x0,y0),(x1,y1) in zip(points,points[1:]+points[:1]):
            for tri in [(0,1,2),(0,2,3)]:
                if missing and y0==y1==y and tri==(0,2,3): continue
                print('facet normal',y1-y0,x0-x1,0,'\n outer loop',file=stream)
                vertices=[(x0,y0,-1),(x1,y1,-1),(x1,y1,1),(x0,y0,1)]
                for v in tri: print('  vertex',*vertices[v],file=stream)
                print(' endloop\nendfacet',file=stream)
        # Close the prism in 3D too. End caps have no contribution in the active x-y section.
        for z in [-1,1]:
            for tri in [(0,1,2),(0,2,3)]:
                print('facet normal',0,0,z,'\n outer loop',file=stream)
                for v in (tri if z>0 else reversed(tri)): print('  vertex',*points[v],z,file=stream)
                print(' endloop\nendfacet',file=stream)
        print('endsolid plane',file=stream)
    replace('solvers/numerics.yaml','CENTRAL2',diff)
    if thermal:
        replace('models/IBM.yaml','stationaryNoSlipAdiabatic',f'stationaryNoSlip\n  temperature: {{type: {thermal}, value: {value}}}')
    if method!='WENO5': replace('solvers/numerics.yaml','default: WENO5','default: '+method)
    if method=='WENO7':
        replace('mesh/mesh.sfm','101 21 2 3','101 21 2 4')
        replace('mesh/generation.yaml','"nGhost": 3','"nGhost": 4')
    if fd:
        replace('solvers/numerics.yaml','method: StateWENO','method: FDWENO')
        flux='fluxSplit: StegerWarming' if fd=='StegerWarming' else 'fluxSplit: LaxFriedrichs\n  waveSpeed: '+('stencilMax' if fd is True else fd)
        replace('solvers/numerics.yaml','flux: LaxFriedrichs',flux)
    (c/'solvers/runtime.yaml').write_text(f"""SonicFile:
  object: solver
  type: runtime
startTime: 0
endTime: 0.001
endStep: 3
CFL: 0.3
maxDeltaT: 0.00001
writeControl: timeStep
writeInterval: 1
writeInitial: {str(initial).lower()}
output:
  jobName: flat
  outputDir: result
parallel:
  enabled: false
  nProcs: 1
  split: [1, 1, 1]
  haloTolerance: 1e-05
""")
    # Keep only the three actual physical fields.
    path=c/'fields/fields.yaml'
    text=path.read_text()
    path.write_text(text[:text.index('epsilon:')]+text[text.index('\np:')+1:])
    ic='SonicFile:\n  object: fields\n  type: internalField\nrho:\n  uniform: 1.225\np:\n  uniform: 101325.0\nU:\n'
    if shear:
        ic+='  default: [0, 0, 0]\n'
        with (c/'mesh/mesh.sfm').open('a') as mesh:
            for j in range(21):
                ids=[(k*21+j)*101+i for k in range(2) for i in range(101)]
                print(f'\nrow{j} {len(ids)}',file=mesh)
                for i in range(0,len(ids),10): print(*ids[i:i+10],file=mesh)
                d=j-y
                ic+=f'  row{j}: [{.1*d+.00005*d**3:.17g}, 0, 0]\n'
    else: ic+='  uniform: [0, 0, 0]\n'
    (c/'fields/internalField.yaml').write_text(ic)
    bc='SonicFile:\n  object: fields\n  type: boundaries\n'
    for field in ['U','p','rho']:
        bc+=field+':\n  Left: zeroGradient\n  Right: zeroGradient\n  sideWalls: zeroGradient\n  frontBack: empty\n'
    if three: bc=bc.replace('frontBack: empty','frontBack: zeroGradient')
    (c/'fields/boundaries.yaml').write_text(bc)

for name in sys.argv[2:] or cases:
    c=out/name
    opts=cases[name]
    make_case(c,**opts)
    env=dict(os.environ,TMPDIR=str(c.resolve()),SF_HIGH_ORDER_TRACE='1',SF_HIGH_ORDER_TRACE_STEP='0')
    if not opts.get('error'):
        path=c/'result/checkpoints'
        path.mkdir()
        env['SF_HIGH_ORDER_CHECKPOINT_DIR']=str(path.resolve())
    with (c/'run.log').open('w') as log:
        proc=subprocess.run([exe,'run',c],stdout=log,stderr=subprocess.STDOUT,env=env)
    text=(c/'run.log').read_text()
    expected=opts.get('error')
    steps=re.findall(r'Step time: time=([^,]+), dt=([^\s]+)',text)
    print(name,'status',proc.returncode,'steps',steps,'expected',expected,flush=True)
    if expected:
        assert proc.returncode!=0 and expected in text and not steps,name
    else:
        assert proc.returncode==0 and len(steps)==3 and float(steps[-1][0])==3.e-5,name
        assert all(float(dt)==1.e-5 for _,dt in steps)
        assert 'IBM ViscousCompatibility:' in text and 'Diffusion recipe  : central6Explicit' in text
        assert 'IBM disconnected faces: 0' in text
        assert '12 triangle(s), watertight=true' in text
        assert 'packed read -> side-specific sample publication: conservative (5 components)' in text
        order=opts.get('order',5)
        assert f'IBM ViscousCompatibility: order={order} degree={order+1}' in text
        assert not re.search(r'(?<!\w)(nan|[-+]?inf)(?!\w)',text,re.I)

