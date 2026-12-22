import xml.etree.ElementTree as ET
import numpy as np
from pathlib import Path
import sys
for name in ['box','sheet','cylinder','wing','sphere']:
    c=Path(sys.argv[1])/name
    log=(c/'run.log').read_text()
    split={'sheet':16,'wing':4}.get(name,0)
    assert 'Step time: time=1.000000e-08' in log and f'IBM disconnected faces: {split}\n' in log
    print(name)
    for line in log.splitlines():
        if 'Wall distance seeds:' in line or 'Eikonal sweep cycles:' in line:
            print(line)
        elif line.startswith('[SF] IBM') and any(v in line for v in ['STL loaded','seeds','cycles','fluid cells','slots','side-specific','disconnected']): print(line)
    for step in (0,1):
        a={v.get('Name'):np.fromstring(v.text,sep=' ') for v in ET.parse(c/f'result/{name}_{step:06}.vts').iter('DataArray')}
        assert all(np.isfinite(v).all() for v in a.values())
        f=a['IBMCellType']==0
        q=np.stack([a[key] for key in ['rho','MomentumX','MomentumY','MomentumZ','TotalEnergyDensity']],axis=1)[f]
        u=np.linalg.norm(a['U'].reshape(-1,3)[f],axis=1)
        p=a['p'][f]
        print(step,len(q),'sums',*q.sum(0),'maxU',u.max(),'L2',np.linalg.norm(u),'rho',min(q[:,0]),max(q[:,0]),'p',min(p),max(p))
        assert u.max()<1e-10 and max(abs(p-101325))<1e-7 and max(abs(q[:,0]-1.225))<1e-12
