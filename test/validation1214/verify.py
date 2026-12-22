"""Refine only the active Cartesian axis, compare both exterior constraints."""
import math,json,shutil,subprocess,xml.etree.ElementTree as ET
from pathlib import Path
last={}
for kind in ['reject5','baseline','high','wave']:
    for n in ([16] if kind in ('reject5','baseline') else [16,32,64,128]):
        src=Path('../validation1213/ilw'+str(n))
        p=Path(kind+str(n))
        shutil.copytree(src,p,ignore=shutil.ignore_patterns('*.log','result','._*'))
        if kind!='baseline':
            f=p/'solvers/which.yaml'
            f.write_text(f.read_text().replace('ScalarDiffusionCentral2','ScalarDiffusionCentral6'))
        if kind in ('high','wave'):
            f=p/'mesh/mesh.sfm'
            f.write_text(f.read_text().replace(' 5 5 3\n',' 5 5 4\n',1))
            f=p/'solvers/numerics.yaml'
            a=json.loads(f.read_text())
            a['boundaryReconstruction']['order']=7
            f.write_text(json.dumps(a,indent=2))
        k=math.pi*(3 if kind=='wave' else 1)
        def exact(x,t):
            return 1-x+.2*math.sin(k*x)*math.exp(-.03*k*k*t),1+.25*math.cos(k*x)*math.exp(-.08*k*k*t)
        if kind=='wave':
            f=p/'fields/internalField.yaml'
            a=json.loads(f.read_text())
            for i in range(n+1):
                a['dye']['x'+str(i)],a['salt']['x'+str(i)]=exact(i/n,0)
            f.write_text(json.dumps(a,indent=2))
        with (p/'run.log').open('w') as log:
            rc=subprocess.call(['../../build/sonicSolver','run',str(p)],stdout=log,stderr=subprocess.STDOUT)
        output=(p/'run.log').read_text()
        if kind=='reject5':
            assert rc and 'requires ILW order' in output,output[-500:]
            print(p,'expected rejection')
            continue
        assert rc==0 and output.count('Scalar step:')==200 and 'step=200, time=0.020000' in output, output[-500:]
        file=Path('result/nativePair_000200.vts')
        if kind=='baseline': assert (src/file).read_bytes()==(p/file).read_bytes()
        data={e.get('Name'):list(map(float,e.text.split())) for e in ET.parse(p/file).findall('.//DataArray')}
        for j,q in enumerate(['dye','salt']):
            errors=[abs(v-exact(x,.02)[j]) for x,v in zip(data[None][::3],data[q])]
            assert len(errors)==25*(n+1) and all(map(math.isfinite,errors))
            key=kind,q
            e=max(errors)
            print(p,q,e,math.log2(last[key]/e) if key in last else '-',math.sqrt(sum(v*v for v in errors)/len(errors)),flush=True)
            if n==64 or (n==128 and kind=="wave"):
                assert math.log2(last[key]/e)>=5, (p,q,e)
            last[key]=e
# Remove the user cap as the limiting factor to exercise the stage CFL check.
p=Path('cfl128')
shutil.copytree('high128',p,ignore=shutil.ignore_patterns('result','*.log','._*'))
f=p/'solvers/runtime.yaml'
a=json.loads(f.read_text())
a.update(maxDeltaT=.001,endStep=2,writeInterval=1)
f.write_text(json.dumps(a,indent=2))
with (p/'run.log').open('w') as log:
    subprocess.run(['../../build/sonicSolver','run',str(p)],stdout=log,stderr=subprocess.STDOUT,check=True)
dt=.5/((136/45)*.08*128**2)
steps=[line for line in (p/'run.log').read_text().splitlines() if 'Scalar step:' in line]
print('CFL',dt,steps)
assert len(steps)==2 and all('dt=%.6f'%dt in line for line in steps)
