from pathlib import Path
import numpy as np,collections
Path("mesh/geometry").mkdir(parents=True,exist_ok=True)
v=[]
with open('../../createMesh/mesh/impellerWall.stl') as src,open('mesh/geometry/impellerWall.stl','w') as dst:
 for line in src:
  a=line.split()
  if a and a[0]=='vertex':
   p=tuple(float(i)*.001 for i in a[1:])
   v.append(p)
   line='      vertex '+' '.join(map(str,p))+'\n'
  dst.write(line)
a=np.array(v)
print(len(v)//3,a.min(0),a.max(0),np.unique(a,axis=0).shape)
print([np.linalg.norm(np.delete(a,i,1),axis=1).max() for i in range(3)])
print(collections.Counter(collections.Counter(tuple(sorted((v[i+j],v[i+(j+1)%3]))) for i in range(0,len(v),3) for j in range(3)).values()))
