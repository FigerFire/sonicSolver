from pathlib import Path
import json,shutil,subprocess,math,xml.etree.ElementTree as ET
def run(p):
    with (p/'run.log').open('w') as log:
        subprocess.run(['../../build/sonicSolver','run',str(p)],stdout=log,stderr=subprocess.STDOUT,check=True)
import argparse
parser=argparse.ArgumentParser()
parser.add_argument('--order',type=int,choices=[7,9],required=True)
order=parser.parse_args().order
for mode in ('mixed','corner'):
    last=None
    for n in (16,32,64):
        p=Path(('nine' if order==9 else '')+mode+str(n))
        shutil.copytree('../validation1215/constant'+str(n),p,ignore=shutil.ignore_patterns('result','*.log','._*'))
        def edit(name):
            f=p/(name+'.yaml')
            files[f]=json.loads(f.read_text())
            return files[f]
        files={}
        for b in edit('solvers/which')['bindings']:b['method']='ScalarDiffusionCentral6'
        edit('solvers/numerics')['boundaryReconstruction']={'method':'ILW','order':order}
        bc=edit('fields/boundaries')
        ic=edit('fields/internalField')
        k=2*math.pi
        def wave(x,y):return math.sin(k*x)*(math.cos(k*y) if mode=='mixed' else math.sin(k*y))
        for q in ['dye','salt']:
            for face in ['Left','Right','Bottom','Top']:
                bc[q][face]=({'type':'zeroGradient'} if mode=='mixed' and face in ('Bottom','Top') else {'type':'fixedValue','value':1,'timeDerivative':0})
            for i in range(n+1):
                for j in range(n+1):ic[q][f'p{i}_{j}']=1+.2*wave(i/n,j/n)
        for f,a in files.items():f.write_text(json.dumps(a,indent=2))
        if order==9:
            mesh=p/'mesh/mesh.sfm'
            mesh.write_text(mesh.read_text().replace(' 2 4\n',' 2 5\n',1))
        run(p)
        def read(t):
            return {a.get('Name'):list(map(float,a.text.split())) for a in ET.parse(p/f'result/nativePair_{t:06}.vts').findall('.//DataArray')}
        a,b=read(0),read(1)
        errors=[]
        for q,D in [('dye',.03),('salt',.08)]:
            err=[abs((u-v)/.0001+.4*D*k*k*wave(x,y)) for x,y,u,v in zip(a[None][::3],a[None][1::3],b[q],a[q])]
            assert len(err)==2*(n+1)**2 and all(map(math.isfinite,err))
            errors.append(max(err))
        print(p,errors,[math.log2(x/y) for x,y in zip(last,errors)] if last else '-',flush=True)
        if last and order==9:assert all(x/y>32 for x,y in zip(last,errors))
        last=errors
