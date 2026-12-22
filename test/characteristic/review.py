"""Audit the native VTK state, reconstruct total quantities, and measure reflected waves."""
from pathlib import Path
import numpy as np
import xml.etree.ElementTree as ET
import hashlib,json,re,sys
R=287.697668448209
root=Path(sys.argv[1]) if len(sys.argv)>1 else Path('.')
names=['original_subsonicCascade','original_transonicCascade','subsonicCascade','transonicCascade',
       'viscosity200','viscosity300','viscosity900','static','outgoing']
def frames(d):
    entries=ET.parse(next((d/'result').glob('[!.]*.pvd'))).findall('.//DataSet')
    assert len(entries)==(15 if d.name in ['static','outgoing'] else 4)
    for entry in entries:
        file=d/'result'/entry.get('file')
        grid=ET.parse(file)
        nx,ny,nz=[1+int(v) for v in grid.find('StructuredGrid').get('WholeExtent').split()[1::2]]
        arrays={}
        for node in grid.findall('.//PointData/DataArray'):
            name=node.get('Name')
            if name.startswith('BC_'):continue
            val=np.fromstring(node.text,sep=' ').reshape(nz,ny,nx,-1)
            assert np.isfinite(val).all() and np.array_equal(val[:,0],val[:,-1]),(file,name)
            arrays[name]=val[0,:-1,:,0] if val.shape[-1]==1 else val[0,:-1]
        yield float(entry.get('timestep')),arrays

def check(name):
    d=root/name
    old=name.startswith('original_')
    sub=name.endswith('subsonicCascade')
    trans=name.endswith('transonicCascade')
    gas=name.startswith('viscosity')
    pulse=name in ['static','outgoing']
    cp=1005 if sub else 1004 if trans else 1007
    g=cp/(cp-R)
    steps=re.findall('Step time: .*',(d/'run.log').read_text())
    assert len(steps)==(560 if pulse else 3),name
    if old:
        baseline=json.loads(Path('baseline.txt').read_text())[name[9:]]
        assert steps==baseline['times'] and len(baseline['files'])==5
        for file,digest in baseline['files'].items():
            assert hashlib.sha256((d/'result'/file).read_bytes()).hexdigest()==digest,file
    reference=float(name[9:]) if gas else 300
    p0=(100 if gas else 1e5)*(1+40**2/(2*cp*reference))**(cp/R)
    t0=reference+40**2/(2*cp)
    direction=np.array([1.,0.,0.])
    if sub:p0,t0,direction=120000,304.975,np.array([.5,.86605,0.])
    if trans:p0,t0,direction=115000,296.17,np.array([.574648212,.8184,0.])
    direction/=np.linalg.norm(direction)
    peaks=[];inlet=[];outlet=[];props=[];times=[]
    with (d/'metrics.txt').open('w') as f:
        print('t | rho min/max | p min/max | T min/max | [rho mx my mz E] sums | RMS',file=f)
        for t,a in frames(d):
            times.append(t)
            p,T,u,rho=a['p'],a['Temperature'],a['U'],a['rho']
            mask=a.get('IBMCellType',np.zeros_like(p))==0
            assert np.all(p[mask]>0) and np.all(rho[mask]>0) and np.all(T[mask]>0)
            q=np.stack([a[key][mask] for key in ['rho','MomentumX','MomentumY','MomentumZ','TotalEnergyDensity']])
            print(t,*[x for v in (rho,p,T) for x in (v[mask].min(),v[mask].max())],*q.sum(axis=1),*np.sqrt(np.mean(q*q,axis=1)),file=f)
            if old:continue
            v=u[:,0]
            total=T[:,0]+np.sum(v*v,axis=1)/(2*cp)
            press=p[:,0]*(total/T[:,0])**(cp/R)
            inlet.append([abs(press-p0).max(),abs(total-t0).max(),abs(v/np.linalg.norm(v,axis=1)[:,None]-direction).max()])
            if sub or name=='outgoing':
                tref,un=(288.15,90) if sub else (300,40)
                j=u[:,-1,0]-2*np.sqrt(g*R*T[:,-1])/(g-1)
                outlet.append(abs(j-(un-2*np.sqrt(g*R*tref)/(g-1))).max())
            else:outlet.append(abs(p[:,-1]-(100 if gas else 1e5)).max())
            if gas or trans:
                mu=1.512e-6*T**1.5/(T+120)
                props.append([abs(a['MolecularViscosity'][mask]/mu[mask]-1).max(),abs(a['ThermalConductivity'][mask]/(mu[mask]*cp/.75)-1).max()])
            if pulse:
                peak=abs(p[:,1:-1]-1e5).max()
                print('wave',t,peak,file=f)
                if .00175<t<.0026:peaks.append(peak)
    print(name,'frames',len(times),'final',times[-1],'rho/p extremes',rho[mask].min(),rho[mask].max(),p[mask].min(),p[mask].max())
    if old:
        print('original VTS, PVD and step times identical')
        return
    print('max errors p0,T0,direction',np.max(inlet,axis=0),'outlet',max(outlet))
    assert np.all(np.max(inlet,axis=0)<[1e-7,1e-9,1e-11]) and max(outlet)<1e-7
    if props:
        print('max relative errors mu,k',np.max(props,axis=0))
        assert np.max(props)<1.e-12
    if gas:
        h=.001
        mu=1.512e-6*reference**1.5/(reference+120)
        diffusivity=mu*max(4/3,g/.75)/(100/(R*reference))
        expected=.2/((40+2*np.sqrt(g*R*reference))/h+4*diffusivity/h**2)
        print('mu k dt expected and computed',mu,mu*cp/.75,expected,times[1])
        assert np.allclose(np.diff(times),expected,rtol=1.e-9,atol=0)
    if pulse:
        print('return peak Pa',max(peaks))
        return max(peaks)
if __name__=='__main__':
    results={name:check(name) for name in names}
    ratio=results['outgoing']/results['static']
    print('nonreflecting / pressure reflected peak',ratio)
    assert results['static']>50 and ratio<.05
