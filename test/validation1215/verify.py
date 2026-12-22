"""One-step spatial MMS, trapezoidal mass balance and frozen ILW regression."""
from pathlib import Path
import shutil,json,subprocess,xml.etree.ElementTree as ET
from math import cos,sin,pi,fsum,log2
def clone(name,src):
    p=Path(name)
    shutil.copytree(src,p,ignore=shutil.ignore_patterns('result','*.log','._*'))
    return p
def run(p):
    with (p/'run.log').open('w') as log:
        subprocess.run(['../../build/sonicSolver','run',str(p)],stdout=log,stderr=subprocess.STDOUT,check=True)
def planar(p,n,variable):
    def edit(key):
        f=p/(key+'.yaml')
        a=json.loads(f.read_text())
        files[f]=a
        return a
    files={}
    edit('solvers/numerics').update(time={'default':'forwardEuler'},boundaryReconstruction={'method':'Linear'})
    edit('solvers/runtime').update(endTime=dt,endStep=1,writeInterval=1,maxDeltaT=dt)
    for b in edit('solvers/which')['bindings']: b['method']='ScalarDiffusionCentral6Even'
    if variable:
        edit('fields/fields')['salt']['dimensions']=[0,2,-1,0,0,0,0]
        edit('solvers/equationRegistry')['add']['spreadDye']['rhs']['args'][0]={'symbol':'salt'}
    bc=edit('fields/boundaries')
    ic=edit('fields/internalField')
    for q in ['dye','salt']:
        ic[q]={'default':0}
        for face in bc[q]:bc[q][face]={'type':'empty' if face in ('Front','Back') else 'symmetry'}
    sets={};points=[]
    for z in [0,.01]:
        for j in range(n+1):
            for i in range(n+1):
                key=f'p{i}_{j}'
                ic['dye'][key]=1+.2*cos(k*i/n)*cos(k*j/n)
                ic['salt'][key]=.03+.01*cos(k*i/n)
                for flag,label in [(True,key),(i==0,'Left'),(i==n,'Right'),(j==0,'Bottom'),(j==n,'Top'),(z==0,'Front'),(z>0,'Back')]:
                    if flag:sets.setdefault(label,[]).append(len(points))
                points.append(f'{i/n} {j/n} {z}')
    (p/'mesh/mesh.sfm').write_text(f'#Information\n{n+1} {n+1} 2 4\n\n#Point\n'+'\n'.join(points)+''.join('\n\n#'+a+'\n'+' '.join(map(str,v)) for a,v in sets.items())+'\n')
    for f,a in files.items():f.write_text(json.dumps(a,indent=2))
def read(p,t):
    return {a.get('Name'):list(map(float,a.text.split())) for a in ET.parse(p/f'result/nativePair_{t:06}.vts').findall('.//DataArray')}
dt=.0001;k=2*pi
for n in (16,32,64,128):
    src=Path('../validation1214/high'+str(n))
    p=clone('ilw'+str(n),src)
    run(p)
    f='result/nativePair_000200.vts'
    assert (p/f).read_bytes()==(src/f).read_bytes()
    print(p,'identical',flush=True)
for variable in (False,True):
    last=None
    for n in (16,32,64):
        p=clone(('variable' if variable else 'constant')+str(n),'../validation1214/high16')
        planar(p,n,variable)
        run(p)
        a,b=read(p,0),read(p,1)
        assert a[None]==b[None] and len(a['dye'])==2*(n+1)**2
        errors=[];mass=[];salt=[]
        for i,(x,y) in enumerate(zip(a[None][::3],a[None][1::3])):
            c=cos(k*x);v=cos(k*y)
            D=.03+.01*c if variable else .03
            exact=-.4*k*k*D*c*v+(.002*k*k*sin(k*x)**2*v if variable else 0)
            delta=b['dye'][i]-a['dye'][i]
            errors.append(abs(delta/dt-exact))
            w=(.5 if x in (0,1) else 1)*(.5 if y in (0,1) else 1)/(2*n*n)
            mass.append(w*delta);salt.append(w*(b['salt'][i]-a['salt'][i]))
        e=max(errors)
        print(p,e,log2(last/e) if last else '-',fsum(mass),fsum(salt),flush=True)
        assert abs(fsum(mass))<1e-13 and abs(fsum(salt))<1e-13
        if last:assert last/e>32
        last=e
