"""Preserve the previous two-plane frozen comparison, including the stale-density discrepancy."""
import sys
import json
import re
import xml.etree.ElementTree as ET
import numpy as np
from review import qnames,digest,Path

def raw(d):
    entries=ET.parse(next((d/'result').glob('[!.]*.pvd'))).findall('.//DataSet')
    assert len(entries)==4
    for entry in entries:
        grid=ET.parse(d/'result'/entry.get('file'))
        nx,ny,nz=[1+int(v) for v in grid.find('StructuredGrid').get('WholeExtent').split()[1::2]]
        values={a.get('Name'):np.fromstring(a.text,sep=' ').reshape(nz,ny,nx,-1)
                for a in grid.findall('.//PointData/DataArray') if not a.get('Name').startswith('BC_')}
        yield float(entry.get('timestep')),values

def compare(old,new):
    baseline=json.loads(Path('../characteristic/baseline.txt').read_text())
    for name in ('subsonicCascade','transonicCascade'):
        a=old/('original_'+name)
        b=new/a.name
        print(a,b)
        assert baseline[name]['times']==re.findall('Step time: .*',(a/'run.log').read_text())
        for file,sha in baseline[name]['files'].items(): assert digest(a/'result'/file)==sha
        print('before fix: frozen times and all 5 file hashes match')
        for k,((ta,x),(tb,y)) in enumerate(zip(raw(a),raw(b))):
            assert all(np.array_equal(z[0],z[1]) for z in y.values())
            assert all(np.isfinite(z).all() for z in x.values())
            if not k:
                ids=np.argwhere(np.max(np.abs(x['U']-y['U']),axis=3)>1.e-10)
                sub=name.startswith('sub')
                assert ids.tolist()==[[1,j,0] for j in (range(68,74) if sub else range(63,68))]
                u_bc=np.array([91.50272632530643,158.49187226806325,0.] if sub else [72.98940378077087,103.94973273523887,0.])
                assert abs(y['U'][:,:,0]-u_bc).max()<1.e-10
                assert all(np.array_equal(x[z][0],y[z][0]) for z in qnames)
                print('initial changed U nodes [k,j,i]',ids.tolist())
                for i,j,l in ids:
                    v=x['U'][i,j,l]
                    rho=x['rho'][i,j,l,0]
                    assert abs(v*rho-u_bc*1.2062714075081669).max()<1.e-10
                print('initial rho, old U, fixed U',rho,*v,*u_bc)
                print('error in old rhoU - initial_density * U_bc',abs(v*rho-u_bc*1.2062714075081669).max())
            print('step',k,'t(before,after)',ta,tb,'both planes max |delta p|, |delta U|',
                  abs(x['p']-y['p']).max(),abs(x['U']-y['U']).max(),'plane 0 max |delta p|',abs(x['p'][0]-y['p'][0]).max())
            print('  both planes max |delta Q|',*(abs(y[z]-x[z]).max() for z in qnames))
            for tag,w in [('old',x),('new',y)]:
                mask=(w['IBMCellType'][:,:-1,...,0]==0)
                q=np.stack([w[z][:,:-1,...,0][mask] for z in qnames])
                print(' ',tag,'sumQ',*q.sum(axis=1),'rmsQ',*np.sqrt(np.mean(q*q,axis=1)))
        print('after fix: every physical field identical on both empty planes, all frames')

if __name__=='__main__':
    compare(Path(sys.argv[1]),Path(sys.argv[2]))
