"""Verify the independently generated planar cases and first-step stage checkpoints."""
import csv, math, sys, re, xml.etree.ElementTree as ET
from pathlib import Path
assert Path.cwd() == Path(__file__).resolve().parent
base=Path(sys.argv[1])
assert len(base.parts)==1 and base.name not in ('.','..')

def files(name):
    items=(base/name/'result/checkpoints').glob('flow-*.csv')
    paths=sorted(items,key=lambda p:int(p.name.split('-')[2]))
    assert len(paths)==34
    return paths

def read(path):
    with path.open() as f:
        meta=f.readline().split(',')
        return int(meta[3]),float(meta[5]),list(csv.DictReader(f))

def norm(xs):
    return math.sqrt(math.fsum(x*x for x in xs))

def point(row):
    return tuple(float(row[k]) for k in ('x','y','z'))

def state(rows):
    return {point(r):tuple(float(r['Q'+str(c)]) for c in range(5))
            for r in rows if r['interior']=='1' and r['flag']=='0'}

def check_stage(q0,prepared,actual,history):
    # Serial patch. The RHS file identifies exactly the active, updated nodes.
    # Use fsum to combine the four independently recorded residuals.
    dt=1.e-5
    stage=len(history)-1
    max_error=0.
    for xyz,r in history[-1].items():
        for c in range(5):
            if stage<3:
                delta=dt*(.5,.5,1.)[stage]*r[c]
            else:
                delta=(dt/6.)*math.fsum(w*h[xyz][c] for w,h in zip((1,2,2,1),history))
            expect=q0[xyz][c]-delta
            error=abs(actual[xyz][c]-expect)
            scale=max(abs(q0[xyz][c]),abs(delta),abs(expect))
            if stage==3:
                # A nearly cancelling sum may be far below each contributing term.
                terms=[w*h[xyz][c] for w,h in zip((1,2,2,1),history)]
                ordered=terms[0]+terms[1]+terms[2]+terms[3]
                replay=q0[xyz][c]-(dt/6.)*ordered
                assert abs(actual[xyz][c]-replay)<=4*math.ulp(scale),(stage,xyz,c,replay,error)
                scale=max(scale,(dt/6.)*math.fsum(map(abs,terms)))
            assert error<=4*math.ulp(scale), (stage,xyz,c,error)
            max_error=max(max_error,error)
            assert math.isfinite(prepared[xyz][c])
    return max_error

def frames(name):
    directory=base/name/'result'
    datasets=ET.parse(directory/'flat.pvd').findall('.//DataSet')
    expected=[0.,1.e-5,2.e-5,3.e-5]
    assert [float(x.get('timestep')) for x in datasets]==expected[int(name=='noInitial'):]
    first=None
    for dataset in datasets:
        path=directory/dataset.get('file')
        grid=ET.parse(path)
        fields={x.get('Name'):list(map(float,x.text.split())) for x in grid.findall('.//PointData/DataArray')}
        coords=list(map(float,grid.find('.//Points/DataArray').text.split()))
        assert len(coords)==3*4242
        fluid=[i for i in range(4242) if fields['IBMCellType'][i]==0]
        assert len(fluid)==3232 and all((coords[3*i+1]>4.35)==(v==0) for i,v in enumerate(fields['IBMCellType']))
        assert all(math.isfinite(x) for v in fields.values() for x in v)
        u=[tuple(fields['U'][3*i:3*i+3]) for i in fluid]
        assert all(fields['rho'][i]>0 and fields['p'][i]>0 and fields['Temperature'][i]>0 for i in fluid)
        for i,v in zip(fluid,u):
            for k,velocity in zip(('MomentumX','MomentumY','MomentumZ'),v):
                assert abs(fields[k][i]-fields['rho'][i]*velocity)<1.e-12
            expected_p=.4*(fields['TotalEnergyDensity'][i]-.5*fields['rho'][i]*sum(x*x for x in v))
            assert abs(expected_p-fields['p'][i])<1.e-8
            assert abs(fields['p'][i]-287.05*fields['rho'][i]*fields['Temperature'][i])<1.e-8
        if name=='rest':
            assert max(map(norm,u))<1.e-11 and max(abs(fields['p'][i]-101325.) for i in fluid)<1.e-8
        if name.startswith('shear') and not first:
            # At the outer y endpoint the zero-gradient BC has published the adjacent row.
            for i,v in zip(fluid,u):
                y=min(coords[3*i+1],19.)
                d=y-4.35
                assert abs(v[0]-(.1*d+.00005*d**3))<1.e-12 and v[1:]==(0.,0.)
        q=[[fields[key][i] for i in fluid] for key in ['rho','MomentumX','MomentumY','MomentumZ','TotalEnergyDensity']]
        if first is None: first=q
        p=[fields['p'][i] for i in fluid]
        if dataset in [datasets[0],datasets[-1]]:
            print(name,path.name,'time',dataset.get('timestep'),'fluid',len(fluid))
            print('  sums',*[format(math.fsum(a),'.16g') for a in q])
            print('  L2',*[format(norm(a),'.16g') for a in q])
            print('  max |delta Q|',*[format(max(abs(x-y) for x,y in zip(a,b)),'.12g') for a,b in zip(q,first)])
            print('  rho min,max',min(q[0]),max(q[0]),'p min,max',min(p),max(p),'max |U|',max(map(norm,u)))
    if name.startswith('shear'): assert max(abs(x-y) for x,y in zip(q[1],first[1]))>1.e-7

recipes={'state3':'weno3LaxFriedrichs','state7':'weno7LaxFriedrichs','teno':'teno5LaxFriedrichs',
         'fdWeno':'fdWeno5LaxFriedrichs','fdChar':'fdWeno5CharacteristicLF','fdSW':'fdWeno5Steger'}
positive=['rest','shear','noInitial','hot','gradient',*recipes]+[f'shear{n}' for n in range(1,5)]
wall_rows={}
for name in positive:
    frames(name)
    paths=files(name)
    history=[]
    q0=state(read(paths[1])[2])
    assert len(q0)==3232
    previous=q0
    for s,target in enumerate([0.,5.e-6,5.e-6,1.e-5]):
        i=2+8*s
        prepared=state(read(paths[i])[2])
        assert len(prepared)==3232
        # The serial canonical COPY is an identity, with no global owner reductions.
        for j in [i+1,i+2]:
            assert paths[j].read_bytes()==paths[j+2].read_bytes()
            assert all(math.isfinite(float(x)) for row in read(paths[j])[2] for x in row.values())
        stage,t,local=read(paths[i+5])
        assert stage==s and t==target and len(local)==2970
        _,_,glob=read(paths[i+6])
        assert len(glob)==len(local) and all(row['hasGlobal']=='0' for row in glob)
        assert all(a[k]==b[k] for a,b in zip(local,glob) for k in a)
        rhs=[float(row['RL'+str(c)]) for row in local for c in range(5)]
        assert all(map(math.isfinite,rhs))
        history.append({point(r):tuple(float(r['RL'+str(c)]) for c in range(5)) for r in local})
        assert len(history[-1])==2970 and history[-1].keys()==history[0].keys()
        assert all(previous[x]==prepared[x] for x in history[-1])
        _,_,q=read(paths[i+7])
        actual=state(q)
        assert len(actual)==3232
        error=check_stage(q0,prepared,actual,history)
        previous=actual
        stageq=[float(row['Q'+str(c)]) for row in q if row['flag']=='0' for c in range(5)]
        assert all(map(math.isfinite,stageq))
        print('  RK4',stage,'t',t,'face & directional COPY identical, global=0, L2(local), L2(Q)',
              format(norm(rhs),'.14g'),format(norm(stageq),'.14g'),'max RK4 error',format(error,'.9g'))
    text=(base/name/'run.log').read_text()
    assert len(re.findall(r'Step time: time=.*dt=1.000000e-05',text))==3
    assert 'Diffusion recipe  : central6Explicit' in text and ('Convection recipe : '+recipes.get(name,'weno5LaxFriedrichs')) in text
    assert 'stationary no-slip, 2D closed' in text
    assert 'mathematical semantics: boundary closure before spatial operators' in text
    print(' ',re.search(r'IBM ViscousCompatibility: .*',text).group(0))
    # Domain extrema occur far from the wall. A local probe also sees the selected degree.
    probe=(50.,5.,0.)
    wall_rows[name]=history[0][probe]
    if name in ("hot","gradient"): assert abs(wall_rows[name][4])>1.e-5
    print('  first layer (50,5,0) R0',*wall_rows[name],'rhoU after step 1',previous[probe][1])

# A quadratic cannot reproduce this cubic. Degree 3 and higher should give
# the same first characteristic flux and traction up to floating point error.
assert abs(wall_rows['shear1'][1]-wall_rows['shear'][1])>1.e-4
for name in ['shear2','shear3','shear4']:
    assert max(abs(x-y) for x,y in zip(wall_rows[name],wall_rows['shear']))<1.e-10
print('wall probe separates quadratic from cubic and higher degrees')

def changes(a,b):
    return [i for i,(x,y) in enumerate(zip(files(a),files(b))) if x.read_bytes()!=y.read_bytes()]
diff=changes('shear','noInitial')
assert diff in ([],[0])
_,_,a=read(files('shear')[0])
_,_,b=read(files('noInitial')[0])
assert len(a)==len(b) and all(x==y for x,y in zip(a,b) if x['boundary']=='0')
for s in [1,2,3]:
    f=f'flat_{s:06}.vts'
    assert (base/'shear/result'/f).read_bytes()==(base/'noInitial/result'/f).read_bytes()
print('writeInitial differences before BC only',diff,'all 33 prepared checkpoints and 3 VTS identical')
for p in sorted(base.glob('*/run.log')):
    if p.parent.name in positive: continue
    text=p.read_text()
    assert 'Step time:' not in text
    print(p.parent.name, text.strip().splitlines()[-1])

