"""Report stored fields and fluid-node sums. No time integration or mesh changes."""
from pathlib import Path
import numpy as np
import xml.etree.ElementTree as ET
import sys
for name in sys.argv[1:]:
    case=Path(name)
    periodic='periodic:' in (case/'mesh/mesh.yaml').read_text()
    times=ET.parse(next((case/'result').glob('[!.]*.pvd'))).findall('.//DataSet')
    print(name,len(times))
    for step in times:
        file=case/'result'/step.get('file')
        grid=ET.parse(file)
        nx,ny,nz=[1+int(v) for v in grid.find('StructuredGrid').get('WholeExtent').split()[1::2]]
        arrays={}
        for node in grid.findall('.//PointData/DataArray'):
            if node.get('Name') in ['rho','p','U','Temperature','SoundSpeed','TotalEnergyDensity','TurbulenceK','omega','TurbulentViscosity','IBMCellType','MomentumX','MomentumY','MomentumZ']:
                data=np.fromstring(node.text,sep=' ').reshape(nz,ny,nx,-1)
                if periodic:assert np.array_equal(data[:,0],data[:,-1]),(name,node.get('Name'))
                arrays[node.get('Name')]=data[0,:ny-int(periodic),:,:]
        fluid=arrays.get('IBMCellType',np.zeros_like(arrays['rho']))[:,:,0]==0
        a={key:v[fluid].ravel() for key,v in arrays.items()}
        assert all(np.isfinite(v).all() for v in a.values())
        print(step.get('timestep'),file.name,'fluid',fluid.sum())
        for key in ['rho','p','Temperature','TurbulenceK','omega','TurbulentViscosity']:
            if key in a:print(key,a[key].min(),a[key].max())
        print('sums, rms [rho,mx,my,mz,E]',[(a[k].sum(),np.sqrt(np.mean(a[k]**2))) for k in ['rho','MomentumX','MomentumY','MomentumZ','TotalEnergyDensity']])
