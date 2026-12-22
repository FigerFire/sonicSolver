"""Check the registered PVD collection and exposed nodal fields."""
from pathlib import Path
import math,collections,xml.etree.ElementTree as ET
root=Path('cylinder/result')
files=ET.parse(root/'cylinderFlowViscousGhost.pvd').findall('.//DataSet')
assert [float(f.get('timestep')) for f in files]==[0,.01,.02]
log=Path('cylinder/run.log').read_text()
print('steps',log.count('Step time:'))
for f in files:
    a={i.get('Name'):list(map(float,i.text.split())) for i in ET.parse(root/f.get('file')).findall('.//DataArray')}
    assert all(math.isfinite(x) for v in a.values() for x in v)
    print(f.get('timestep'),collections.Counter(a['IBMCellType']))
    for name in ['rho','p','Temperature','SoundSpeed','TotalEnergyDensity','MomentumX','MomentumY','MomentumZ']:
        v=[x for x,g in zip(a[name],a['vtkGhostType']) if g==0]
        assert len(v)==4102
        if name in ['rho','p','Temperature','SoundSpeed']:assert min(v)>0
        print(name,min(v),max(v))
