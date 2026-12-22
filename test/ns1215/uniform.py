"""Constant manufactured solution via the full conservative stage."""
from pathlib import Path
import subprocess,shutil,xml.etree.ElementTree as ET,math
p=Path('uniform')
shutil.copytree('../IBM/cylinderFlowViscousGhost',p,ignore=shutil.ignore_patterns('result','*.log','._*'))
f=p/'models/models.yaml'
f.write_text(f.read_text().split('IBM:')[0].replace('cylinder:\n  type: geometry\n  file: models/cylinder.yaml\n',''))
f=p/'solvers/numerics.yaml'
f.write_text(f.read_text().replace('CENTRAL2','CENTRAL6'))
f=p/'solvers/runtime.yaml'
f.write_text(f.read_text().replace('endTime: 0.02','endTime: 0.00001').replace('writeInterval: 0.01','writeInterval: 0.00001'))
with (p/'run.log').open('w') as log:
    subprocess.run(['../../build/sonicSolver','run',str(p)],stdout=log,stderr=subprocess.STDOUT,check=True)
frames=sorted((p/'result').glob('cylinderFlow*.vts'))
assert len(frames)==2
a,b=[{i.get('Name'):list(map(float,i.text.split())) for i in ET.parse(f).findall('.//DataArray')} for f in frames]
for q in ['rho','p','U','TotalEnergyDensity']:
    assert all(map(math.isfinite,b[q]))
    e=max(abs(x-y) for x,y in zip(a[q],b[q]))
    print(q,e)
    assert e<1e-10
