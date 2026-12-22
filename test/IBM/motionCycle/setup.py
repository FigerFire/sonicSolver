from pathlib import Path
import numpy as np
import xml.etree.ElementTree as ET
import shutil
root=Path("stage")
src=root/"mesh/geometry/impellerWall.stl"
lines=src.read_text().splitlines()
tri=np.array([list(map(float,l.split()[1:])) for l in lines if l.strip().startswith("vertex")]).reshape(-1,3,3)
data={a.get('Name'):np.fromstring(a.text,sep=' ') for a in ET.parse(next(root.glob('result/*000.vts'))).iter('DataArray')}
xyz=data[None].reshape(-1,3)
events=[]
for y in np.unique(xyz[:,1]):
    # Intersect STL with the grid plane and each node orbit in the reference frame.
    a=tri;b=np.roll(tri,1,axis=1)
    mask=(a[:,:,1]>y)!=(b[:,:,1]>y)
    a=a[mask];b=b[mask]
    ends=(a+(b-a)*((y-a[:,1])/(b[:,1]-a[:,1]))[:,None]).reshape(-1,2,3)
    if not len(ends): continue
    z=ends[:,:,0]+1j*ends[:,:,2]
    u=z[:,0];d=z[:,1]-u
    for i in np.where((xyz[:,1]==y)&(np.hypot(xyz[:,0],xyz[:,2])<0.114))[0]:
        w=xyz[i,0]+1j*xyz[i,2]
        if abs(w)<1e-10: continue
        A=abs(d)**2;B=(d*u.conjugate()).real;C=abs(u)**2-abs(w)**2
        D=B**2-A*C
        ok=D>0
        for sign in (-1,1):
            t=(-B[ok]+sign*np.sqrt(D[ok]))/A[ok]
            points=(u[ok]+t*d[ok])[(t>0)&(t<1)]
            for angle in np.angle(points/w)%(2*np.pi):
                events.append((angle,i))

inside=data['IBMCellType']!=0
events.sort()
cross=[]
for angle,i in events:
    if angle>1.55:break
    cross.append((angle,i,int(inside[i])))
    inside[i]=not inside[i]
first=next(a for a,i,f in cross if not f)
delta=2e-6*2*np.pi
def score(t):
    hits=[(int((a-t)/delta),f) for a,i,f in cross if t<a<t+16*delta]
    return min(len(set(k for k,v in hits if v==f)) for f in (0,1)),len(set(hits))
start=max((a-1.5*delta for a,i,f in cross if i%2==0 and a>2*delta),key=score)
for name,theta,dt,steps in [('cover',first-1.5e-8*2*np.pi,1e-8,3),('cycle',start,2e-6,16)]:
    dst=Path(name)
    print(name,theta,[(round((a-theta)/(2*np.pi*dt),5),i,f) for a,i,f in cross if theta<a<theta+steps*2*np.pi*dt])
    dst.mkdir()
    for name in ['mesh','fields','solvers','models']: shutil.copytree(root/name,dst/name)
    shutil.copy(root/'case.yaml',dst)
    p=dst/'models/IBM.yaml'
    p.write_text(p.read_text().replace('geometryUpdate: stage','geometryUpdate: step'))
    lines=src.read_text().splitlines()
    for j,l in enumerate(lines):
        v=l.split()
        if v and v[0] in ('vertex','facet'):
            x,y,z=map(float,v[-3:])
            w=(x+1j*z)*np.exp(-1j*theta)
            lines[j]=' '.join(v[:-3]+list(map(str,[w.real,y,w.imag])))
    (dst/src.relative_to(root)).write_text('\n'.join(lines)+'\n')

    p=dst/'solvers/runtime.yaml'
    p.write_text(p.read_text().replace('endStep: 3',f'endStep: {steps}').replace('maxDeltaT: 1e-8',f'maxDeltaT: {dt}'))
