from setup import *
p=clone('laminar','final/sst')
update(p,'solvers/runtime',endTime=1.,endStep=10000,maxDeltaT=.0001,writeInterval=500)
update(p,'solvers/numerics',time={'default':'forwardEuler'},terms={'convection':'primitiveUpwind1','diffusion':'central2Explicit'})
f=p/'models/models.yaml';d=json.loads(f.read_text());del d['turbulence'];f.write_text(json.dumps(d,indent=2))
for n in ('boundaries','internalField'):
 f=p/('fields/'+n+'.yaml');f.write_text(f.read_text().split('\nk:')[0]+'\n')
