from pathlib import Path
import numpy as np
import xml.etree.ElementTree as ET
def read(case,n):
    r=ET.parse(Path(case)/'result'/f'impellerWall_{n:06}.vts')
    a={v.get('Name'):np.fromstring(v.text,sep=' ') for v in r.iter('DataArray')}
    assert all(np.isfinite(v).all() for v in a.values())
    return a
for case in ['stage','step']:
    last=None
    for n in range(4):
        a=read(case,n)
        f=a['IBMCellType']==0
        u=a['U'].reshape(-1,3)
        p=a['p'];rho=a['rho']
        assert min(p[f].min(),rho[f].min())>0
        print(case,n,f.sum(),'p',p[f].min(),p[f].max(),'rho',rho[f].min(),rho[f].max(),'maxU',np.linalg.norm(u[f],axis=1).max(),'norm',np.linalg.norm(u[f]))
        q=np.stack([a[key] for key in ['rho','MomentumX','MomentumY','MomentumZ','TotalEnergyDensity']],axis=1)
        print('sums',*q[f].sum(0))
        if case=='stage':
            b=read('../impellerWall',n)
            print('max differences',{k:float(abs(v-b[k]).max()) for k,v in a.items() if not np.array_equal(v,b[k])})
        if last is not None:
            common=f&last
            print('common max dp du',abs(p[common]-oldp[common]).max(),np.linalg.norm(u[common]-oldu[common],axis=1).max())
            if case=='step' and n==2:
                fresh=f&~last
                assert fresh.sum()==4 and not (last&~f).any()
                print('new sums',*q[fresh].sum(0))
            if case=='step' and n>=2:
                x,y,z=a[None].reshape(-1,3)[fresh].T
                wall=np.stack([z,0*y,-x],axis=1)*2*np.pi
                print('new',np.where(fresh)[0],p[fresh],np.linalg.norm(u[fresh],axis=1),'max rel speed',np.linalg.norm(u[fresh]-wall,axis=1).max())
        last=f;oldp=p;oldu=u
