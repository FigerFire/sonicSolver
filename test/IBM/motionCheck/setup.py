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
    for i in np.where((xyz[:,1]==y)&(data['IBMCellType']!=0))[0]:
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
angle,i=min(events)
theta=angle-1.5e-8*2*np.pi
print('first exposure',angle,i,xyz[i], 'initial rotation',theta)
assert theta>0
dst=Path('step')
dst.mkdir()
for name in ['mesh','fields','solvers','models']: shutil.copytree(root/name,dst/name)
shutil.copy(root/'case.yaml',dst)
p=dst/'models/IBM.yaml'
p.write_text(p.read_text().replace('geometryUpdate: stage','geometryUpdate: step'))
for j,l in enumerate(lines):
    v=l.split()
    if v and v[0] in ('vertex','facet'):
        x,y,z=map(float,v[-3:])
        w=(x+1j*z)*np.exp(-1j*theta)
        lines[j]=' '.join(v[:-3]+list(map(str,[w.real,y,w.imag])))
(dst/src.relative_to(root)).write_text('\n'.join(lines)+'\n')
