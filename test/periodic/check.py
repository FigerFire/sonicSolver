"""Cross-check IBM masks against original OpenFOAM polygon winding and check periodic transport."""
import numpy as np
from pathlib import Path
import json
import xml.etree.ElementTree as ET
import filecmp

def frames(name):
    case=Path(name)/'result'
    for ref in ET.parse(next(case.glob('[!.]*.pvd'))).findall('.//DataSet'):
        g=ET.parse(case/ref.get('file'))
        nx,ny,nz=[1+int(v) for v in g.find('StructuredGrid').get('WholeExtent').split()[1::2]]
        arrays={}
        for d in g.findall('.//DataArray'):
            key=d.get('Name','points')
            if key in ['points','rho','p','U','TotalEnergyDensity','MomentumX','MomentumY','MomentumZ','IBMCellType']:
                arrays[key]=np.fromstring(d.text,sep=' ').reshape(nz,ny,nx,-1)[0]
        yield float(ref.get('timestep')),arrays

for f in sorted(Path('wing/result').glob('threeElementWing*')):
    assert filecmp.cmp(f,Path('wingAfter/result')/f.name,shallow=False),f
    print('identical',f)
for name in ['wingAfter','subsonicCascade','transonicCascade']:
    src='threeElementWing' if name=='wingAfter' else name
    body=json.loads((Path('../openfoam2D')/src/'profiles.json').read_text())
    _,a=next(frames(name))
    x=a['points'][0,:,0]
    y=a['points'][:,0,1]
    mask=np.zeros((len(y),len(x)),dtype=int)
    for p in body['profiles']:
        count=0
        for offset in ([-1,0,1] if body['pitch'] else [0]):
            local=np.zeros_like(mask,dtype=bool)
            for (u,v),(w,z) in zip(p,p[1:]+p[:1]):
                dy=y-body['pitch']*offset
                rows=(dy>v)!=(dy>z)
                if rows.any():
                    local[rows]^=x[None,:]<(u+(dy[rows,None]-v)*(w-u)/(z-v))
            mask+=local
            count+=local.sum()
        print(name,'profile nodes with replicas',count)
    inside=a['IBMCellType'][:,:,0]!=0
    print(name,'overlap, differing flags, first-row body nodes',int((mask>1).sum()),int((inside!=(mask>0)).sum()),int(inside[0].sum()))
    assert not (mask>1).any() and np.array_equal(inside,mask>0)
for name in ['uniform','advection']:
    for t,a in frames(name):
        q=np.array([a[k][:-1,1:-1,0] for k in ['rho','MomentumX','MomentumY','MomentumZ','TotalEnergyDensity']])
        integral=q.sum(axis=(1,2))/64**2
        if t==0:initial=integral.copy()
        delta=integral-initial
        target=1.2 if name=='uniform' else 1.2+.03*np.cos(2*np.pi*(a['points'][:-1,1:-1,1]-60/64-160*t))
        err=q[0]-target
        print(name,t,'density L2 / Linf',np.sqrt(np.mean(err**2)),abs(err).max(),'max row',q[0,:,5].argmax(),'delta',delta)
        assert np.all(np.abs(delta)<1e-10*np.maximum(1.,abs(initial)))
        if name=='uniform':assert abs(err).max()<1.e-12
        else:assert abs(err).max()<1.e-5
assert 'Periodic translation requires matching uniform straight grid lines' in Path('invalid/run.log').read_text()
