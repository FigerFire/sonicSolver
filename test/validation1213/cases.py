from setup import *
from math import *
def mesh(p,n,flow):
 m=n+1;ny,nz=(11,2) if flow else (5,5)
 sets={};points=[]
 for k in range(nz):
  for j in range(ny):
   for i in range(m):
    q=len(points);points.append(f'{i/n} {j/(ny-1)*.25} {k/(nz-1)*.01}')
    for cond,key in [(i==0,'Left'),(i==n,'Right'),(j==0,'sideWalls' if flow else 'Bottom'),(j==ny-1,'sideWalls' if flow else 'Top'),(k==0,'frontBack' if flow else 'Front'),(k==nz-1,'frontBack' if flow else 'Back'),(True,('leftHalf' if i<=n//2 else 'rightHalf') if flow else 'x'+str(i))]:
     if cond:sets.setdefault(key,[]).append(q)
 (p/'mesh/mesh.sfm').write_text(f'#Information\n{m} {ny} {nz} 3\n\n#Point\n'+'\n'.join(points)+''.join('\n\n#'+a+'\n'+' '.join(map(str,v)) for a,v in sets.items())+'\n')
for rank in [1,2,4]:
 p=clone('sod'+str(rank),'seed');mesh(p,100,True)
 shutil.copy('../Sod/sodCase/fields/internalField.yaml',p/'fields')
 f=p/'solvers/runtime.yaml';f.write_text(f.read_text().replace('endStep: 0','endStep: 20').replace('writeInterval: 1','writeInterval: 10').replace('nProcs: 1',f'nProcs: {rank}').replace('split: [1',f'split: [{rank}').replace('enabled: false','enabled: true' if rank>1 else 'enabled: false'))
for n in [16,32,64,128]:
 for method in ['plain','ilw']:
  p=clone(method+str(n),'final/'+method);mesh(p,n,False)
  update(p,'fields/internalField',dye={'default':0,**{'x'+str(i):1-i/n+.2*sin(pi*i/n) for i in range(n+1)}},salt={'default':0,**{'x'+str(i):1+.25*cos(pi*i/n) for i in range(n+1)}})
  update(p,'solvers/runtime',endTime=.02,maxDeltaT=.0001,writeInterval=200,endStep=200)
