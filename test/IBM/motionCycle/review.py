from pathlib import Path
import numpy as np
import xml.etree.ElementTree as ET
import re
for case in ['stage','step','cover','cycle']:
    root=Path(case)
    log=(root/'run.log').read_text()
    events=re.findall('IBM migration t=([^ ]+) fresh=(\\d+) covered=(\\d+) nodal delta.*?=(.*)',log)
    times=[0]+[float(t) for t in re.findall('Step time: time=([^,]+)',log)]
    prev=None
    migration=np.zeros(5)
    print(case,'step time fluid fresh covered minP maxP minRho maxRho maxSpeed L2Speed maxCommonDp maxCommonDu')
    for n,path in enumerate(sorted(root.glob('result/impellerWall_*.vts'))):
        if case in ('stage','step'): assert path.read_bytes()==(Path('../motionCheck')/path).read_bytes()
        a={v.get('Name'):np.fromstring(v.text,sep=' ') for v in ET.parse(path).iter('DataArray')}
        assert all(np.isfinite(v).all() for v in a.values())
        f=a['IBMCellType']==0
        p=a['p'];rho=a['rho'];u=a['U'].reshape(-1,3)
        assert min(p[f].min(),rho[f].min())>0
        q=np.stack([a[key] for key in ['rho','MomentumX','MomentumY','MomentumZ','TotalEnergyDensity']],axis=1)
        total=q[f].sum(0)
        if prev is None: prev=f;oldp=p;oldu=u;start=total
        common=prev&f;fresh=f&~prev;lost=prev&~f
        if fresh.any() or lost.any():
            t,added,removed,d=events.pop(0)
            assert (float(t),int(added),int(removed))==(times[n],fresh.sum(),lost.sum())
            delta=np.fromstring(d,sep=' ')
            if not lost.any(): np.testing.assert_allclose(delta,q[fresh].sum(0),atol=1e-12)
            migration+=delta
            print('changes',np.where(fresh)[0],np.where(lost)[0],'delta',*delta)
        print(n,times[n],f.sum(),fresh.sum(),lost.sum(),p[f].min(),p[f].max(),rho[f].min(),rho[f].max(),np.linalg.norm(u[f],axis=1).max(),np.linalg.norm(u[f]),abs(p[common]-oldp[common]).max(),np.linalg.norm(u[common]-oldu[common],axis=1).max())
        print('sums',*total)
        prev=f;oldp=p;oldu=u
    assert not events and len(times)==n+1==(17 if case=='cycle' else 4)
    print('migration',*migration,'total change',*(total-start))
