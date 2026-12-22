"""Review archived runs under test/ilw3d without changing the solver inputs."""
from pathlib import Path
import hashlib
import io
import json
import re
import sys
import xml.etree.ElementTree as ET
import numpy as np

assert Path.cwd()==Path(__file__).resolve().parent
R=287.697668448209
gamma=1007./(1007.-R)
qnames=['rho','MomentumX','MomentumY','MomentumZ','TotalEnergyDensity']
times_re=r'Step time: time=([0-9.e+-]+), dt=([0-9.e+-]+)'
pulse=['static','outgoing','meanPulse','meanPulseILW','outgoingILW']
invalid={
    'sphereOccluded':'immersed wall obstructs characteristic support',
    'sheetOccluded':'wall cuts characteristic normal',
    'sheetEdge':'wall cuts characteristic tangent',
    'sheetCentral':'boundary requires active CENTRAL6 viscous diffusion',
    'sheetVariable':'constant transport','badSource':'no unbound source terms',
    'badNormal':'insufficient real interior nodes','badTangent':'Insufficient independent tangential nodes',
    'badEdge':'incompatible characteristic/symmetry edge','badPair':'requires meanPressure and relaxationTime together',
    'badExit':'reference outlet must be subsonic','badTime':'finite positive meanPressure',
    'badDirection':'direction must point inward','badConflict':'already supplies the coupled state',
    'badMethod':'Linear or ILW','badLaw':'unknown parameter meanPressure',
    'sphereSparse':'needs 28 independent samples','sheetClosed':'topology does not match',
    'sheetThin':'Visible donor matrix: numerical rank','sheetOrder':'explicit integer order in 1..5'}
stages={'ductEuler':[0.],'ductSSP':[0.,1.,.5]}
wall=['sphere','sphereFine','sheet','sphereDuct']
def digest(file):
    return hashlib.sha256(file.read_bytes()).hexdigest()

def frames(d):
    entries=ET.parse(next((d/'result').glob('[!.]*.pvd'))).findall('.//DataSet')
    for entry in entries:
        file=d/'result'/entry.get('file')
        grid=ET.parse(file)
        nx,ny,nz=[1+int(v) for v in grid.find('StructuredGrid').get('WholeExtent').split()[1::2]]
        arrays={}
        for node in grid.findall('.//PointData/DataArray'):
            name=node.get('Name')
            if name.startswith('BC_'): continue
            value=np.fromstring(node.text,sep=' ').reshape(nz,ny,nx,-1)
            assert np.isfinite(value).all(),(file,name)
            rot={'ductY':1,'ductZ':2}.get(d.name,0)
            if rot:
                value=value.transpose(*(2-(k+rot)%3 for k in (2,1,0)),3)
                if name=='U': value=np.roll(value,-rot,axis=3)
                if name in qnames[1:4]: name=qnames[(qnames.index(name)-1-rot)%3+1]
            if d.name not in wall:
                assert np.array_equal(value[:,0],value[:,-1]),(file,name,'periodic seam')
                value=value[:,:-1]
                if not d.name.startswith('duct'):
                    assert np.array_equal(value[0],value[-1]),(file,name,'empty layers')
                    value=value[:1]
            arrays[name]=value[...,0] if value.shape[-1]==1 else value
        yield float(entry.get('timestep')),arrays

def mean(a,both_symmetric=False):
    w=np.ones(a.shape[0])
    if len(w)>1: w[0]=w[-1]=.5
    if both_symmetric:
        v=np.ones(a.shape[1])
        v[0]=v[-1]=.5
        return np.average(np.average(a,axis=1,weights=v),weights=w)
    return np.average(a.mean(axis=1),weights=w)

def compare_baseline(d,log):
    n=d.name
    baseline=json.loads(Path('reference.txt').read_text())[n]
    assert baseline['times']==re.findall('Step time: .*',log)
    files=baseline['files']
    print('  reference',baseline['source'])
    assert len(files)==(16 if n in pulse else 5)
    for name,value in files.items():
        assert digest(d/'result'/name)==value,(n,name)
    print('  identical SHA256',len(files),'files and every dt/time')

def check_stages(d,dt,actual):
    """Recover J- at each stage and form its RHS again using the complete outlet."""
    files=sorted((d/'result/checkpoints').glob('flow-*.csv'),key=lambda f:int(f.name.split('-')[2]))
    names=('stage boundary-ready Q','candidate face flux before canonical COPY','face flux after canonical COPY',
           'directional residual before canonical COPY','directional residual after canonical COPY',
           'local residual before GlobalDof SUM','global residual after GlobalDof SUM')
    index={}
    for path in files:
        title=path.stem.split('-',3)[-1]
        if title in names:
            with path.open() as f:
                stage=int(f.readline().split(',')[3])
            index[(stage,title)]=path
    high=0.
    slopes=[]
    naive=0.
    expected=0.
    recipe=stages.get(d.name,[0.,.5,.5,1.])
    for s in range(len(recipe)):
        def load(label):
            data=np.loadtxt(index[s,label],delimiter=',',skiprows=2)
            assert np.isfinite(data).all()
            return data
        data=load(names[0])
        q=data[data[:,7]==1,9:].reshape(11,13,25,5)[:,:,-1]
        rho=q[...,0]
        p=(gamma-1.)*(q[...,4]-.5*np.square(q[...,1:4]).sum(axis=2)/rho)
        c=np.sqrt(gamma*p/rho)
        j=q[...,1]/rho-40.-2*(c-np.sqrt(gamma*R*300.))/(gamma-1.)
        high=max(high,np.max(abs(j-expected)))
        slope=2.*mean(p[:,:-1]-1e5)/(.00015*mean((rho*c)[:,:-1]))
        slopes.append(slope)
        if not s:
            naive=abs(slope-2.*np.mean(p-1e5)/(.00015*np.mean(rho*c)))
        if len(recipe)==4:
            expected=dt*([.5,.5,1.][s]*slope if s<3 else np.dot(slopes,[1,2,2,1])/6.)
        elif len(recipe)==3:
            expected=[1.,.25,2./3.][s]*(expected+dt*slope)
        else:
            expected=dt*slope
        before,after=load(names[1]),load(names[2])
        assert np.array_equal(before,after)
        low=after[after[:,2]==0.]
        upper=after[after[:,2]==.16]
        assert len(low)>0 and np.array_equal(low[:,4:],upper[:,4:])
        assert np.array_equal(load(names[3]),load(names[4]))
        local,glob=load(names[5]),load(names[6])
        assert np.array_equal(local,glob[:,:local.shape[1]])
        assert np.all(glob[:,5]==0.) and np.all(glob[:,4]==1.)
    high=max(high,abs(actual-expected))
    print('  first-step stages',len(recipe),'max abs J- error',high,'naive rate gap',naive,
          'canonical faces exact, local owners only')
    assert naive>100. and high<2.e-9

def review(d):
    n=d.name
    log=(d/'run.log').read_text()
    steps=np.array(re.findall(times_re,log),dtype=float)
    if n in invalid:
        assert not len(steps) and invalid[n] in log
        if n in ('sheetOccluded','sheetEdge'):
            assert 'IBM solid cells (including exact wall nodes): 0' in log
        assert len(list((d/'result').glob('[!.]*.vts')))<=int(n=='sheetThin')
        print(d,'rejected',invalid[n])
        return
    original=n.startswith('original_')
    sub,trans='subsonicCascade' in n,'transonicCascade' in n
    duct=n.startswith('duct')
    ibm=n in wall
    joint=n=='sphereDuct'
    reverse=n=='ductReverse'
    expected=6 if duct else 560 if n in pulse else 160 if n.startswith('bias') else 3
    assert len(steps)==expected and np.all(steps[:,1]>0.) and np.all(np.diff(steps[:,0])>0.),d
    schedule=stages.get(n,[0.,.5,.5,1.])
    times={}
    for s,t in re.findall(r'step=0 stage=(\d+) stage-time=([^ ]+)',log):
        times[int(s)]=float(t)
    observed=np.array([times[s] for s in range(len(schedule))])
    assert len(times)==len(schedule) and np.allclose(observed,steps[0,1]*np.array(schedule),rtol=1.e-6,atol=0.)
    print(d,'steps',len(steps),'dt',steps[:,1].min(),steps[:,1].max(),'first stage times',*observed)
    if original or n in ('subsonicCascade','transonicCascade','static','outgoing'):
        compare_baseline(d,log)
    gasR=287.05 if joint else R
    cp=1.4*gasR/.4 if joint else 1005. if sub else 1004. if trans else 1007.
    g=cp/(cp-gasR)
    p0=(101000 if n.startswith('bias') or n=='limit' else 1e5)*(1+40**2/(2*cp*300))**(cp/R)
    t0=300+40**2/(2*cp)
    direction=np.array([-1. if reverse else 1.,0.,0.])
    if sub:p0,t0,direction=120000,304.975,np.array([.5,.86605,0.])
    if trans:p0,t0,direction=115000,296.17,np.array([.574648212,.8184,0.])
    if joint:
        t0=300.+8.**2/(2*cp)
        p0=100300.*(t0/300.)**(cp/gasR)
        assert log.count('ILW order=5 normalSamples=10')==2
    direction/=np.linalg.norm(direction)
    controlled='meanPressure:' in (d/'fields/boundaries.yaml').read_text()
    static='staticPressureOutlet' in (d/'fields/boundaries.yaml').read_text()
    moments=[];peaks=[];end=[];errs=[];shifts=[];ts=[]
    info=io.StringIO()
    print('t rhoMin rhoMax pMin pMax Tmin Tmax sumQ[5] rmsQ[5] pOutMean pOutMin pOutMax acousticPeak JminusShift',file=info)
    for t,state in frames(d):
        ts.append(t)
        rho,p,T,u=(state[label] for label in ('rho','p','Temperature','U'))
        mask=state.get('IBMCellType',np.zeros_like(p))==0
        assert np.all(p[mask]>0.) and np.all(T[mask]>0.) and np.all(rho[mask]>0.)
        q=np.stack([state[key][mask] for key in qnames])
        metrics=[x for v in (rho,p,T) for x in (v[mask].min(),v[mask].max())]+list(q.sum(axis=1))+list(np.sqrt((q*q).mean(axis=1)))
        moments.append(metrics)
        if original:
            left=[91.50272632530643,158.49187226806325,0.] if sub else [72.98940378077087,103.94973273523887,0.]
            assert abs(u[:,:,0]-left).max()<1.e-10
            assert np.max(abs(p[:,:,-1]-100000.))<1.e-7
            assert np.max(abs(rho[:,:,0]-(1.18889075138488 if sub else 1.2603243993179871)))<1.e-12
        if (ibm and not joint) or original:
            print(t,*metrics,'- - - - -',file=info)
            continue
        if duct or joint: assert np.max(abs(u[[0,-1],:,:,2]))<1.e-12
        if joint: assert np.max(abs(u[:,[0,-1],:,1]))<1.e-12
        entry,exit=(-1,0) if reverse else (0,-1)
        v=u[:,:,entry]
        total=T[:,:,entry]+np.sum(v*v,axis=2)/(2*cp)
        press=p[:,:,entry]*(total/T[:,:,entry])**(cp/gasR)
        inlet=[abs(press-p0).max(),abs(total-t0).max(),abs(v/np.linalg.norm(v,axis=2)[:,:,None]-direction).max()]
        pb=p[:,:,exit]
        end.append(mean(pb,joint))
        if static:
            defect=abs(pb-1e5).max()
            shifts.append(0.)
        else:
            tref,un=(288.15,90 if sub else 82) if sub or trans else (300,40)
            if joint: un=8.
            shift=u[:,:,exit,0]*direction[0]/abs(direction[0])-un-2*(np.sqrt(g*gasR*T[:,:,exit])-np.sqrt(g*gasR*tref))/(g-1)
            shifts.append(mean(shift,joint))
            defect=abs(shift-(shifts[-1] if controlled else 0.)).max()
        errs.append(inlet+[defect])
        if trans:
            mu=1.512e-6*T**1.5/(T+120.)
            assert abs(state['MolecularViscosity'][mask]/mu[mask]-1.).max()<2.e-13
            assert abs(state['ThermalConductivity'][mask]/(mu[mask]*cp/.75)-1.).max()<2.e-13
        peak=abs(p[:,:,1:-1]-1e5).max() if n in pulse else 0.
        if n in pulse and .00175<t<.0026: peaks.append(peak)
        print(t,*metrics,end[-1],pb.min(),pb.max(),peak,shifts[-1],file=info)
    assert len(ts)==(15 if n in pulse else 21 if n.startswith('bias') else expected+1)
    assert ts[0]==0. and abs(ts[-1]-steps[-1,0])<1.e-6*ts[-1]
    print('  frames',len(ts),'final',ts[-1],'rho,p,T min/max',*moments[-1][:6])
    if ibm:
        desc=next(line for line in log.splitlines() if 'IBM ViscousCompatibility: order=' in line)
        print(' ',desc)
        assert 'order=5 degree=6' in desc and 'central6Explicit' in log and 'weno5LaxFriedrichs' in log
        assert float(re.search('maxReproduction=([^ ]+)',desc).group(1))<1.e-8
        assert np.count_nonzero(~mask)==(0 if n=='sheet' else 18)
    if errs:
        err=np.max(errs,axis=0)
        print('  inlet p0,T0,direction and exit defect',*err,'pMean',end[0],end[-1],'J- change',shifts[-1])
        assert (err<[1.e-7,1.e-9,1.e-12,1.e-7]).all(),(d,err)
        if controlled:
            assert abs(shifts[0])<1.e-9
            if np.max(np.abs(np.asarray(end)-1.e5))<1.e-7:
                assert np.max(np.abs(shifts))<1.e-9
            else:
                assert abs(shifts[-1])>1.e-9
        if n in ('ductEuler','ductMean','ductSSP'): check_stages(d,ts[1],shifts[1])
        if n.startswith('bias'):
            assert abs(end[-1]-100000.)<10. if controlled else abs(end[-1]-101000.)<1.e-6
        if n=='limit': assert np.array_equal(steps[:,1],np.ones(3)*1.e-6)
        if joint:
            assert abs(end[0]-100300.)<1.e-7 and 100000.<end[-1]<end[0]
            assert np.max(np.abs(p[mask]-100300.))>1.e-6
        if n in pulse:
            print('  peak Pa',max(peaks),'frames in window',len(peaks))
            assert (max(peaks)>90. if static else max(peaks)<10.)
    path=d/'result/metrics.tsv'
    if path.exists(): assert path.read_text()==info.getvalue()
    else:path.write_text(info.getvalue())

def compare_orientation(a,b):
    high=np.zeros(5)
    pressure=0.
    reverse=b.name=='ductReverse'
    for (t,x),(s,y) in zip(frames(a),frames(b)):
        assert abs(s-t)<1.e-14,(t,s,b)
        if reverse:y={key:value[:,:,::-1] for key,value in y.items()}
        pressure=max(pressure,np.max(abs(x['p']-y['p'])))
        for v,key in enumerate(qnames):
            high[v]=max(high[v],np.max(abs(x[key]-(-1 if reverse and v==1 else 1)*y[key])))
    print(b,'max Q differences in aligned frame',*high,'p',pressure)
    assert (high<[1.e-10,1.e-8,1.e-8,1.e-8,1.e-5]).all()

if __name__=='__main__':
    for root in sys.argv[1:]:
        group=Path(root)
        assert group.parent==Path('.') and group.is_dir() and group.name not in ('.','..','')
        print(group,Path(root+'.log').read_text().splitlines()[0])
        for case in sorted(group.iterdir()):
            if (case/'run.log').is_file():review(case)
        for name in ('ductReverse','ductY','ductZ'):
            if (group/name).exists() and (group/'ductMean').exists():
                compare_orientation(group/'ductMean',group/name)
