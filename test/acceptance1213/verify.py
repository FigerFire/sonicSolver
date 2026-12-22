from pathlib import Path
import math,re,xml.etree.ElementTree as ET
def read(n,t):
 root=ET.parse(next(Path('final',n,'result').glob('*%06d.vts'%t)))
 fields={a.get('Name'):list(map(float,a.text.split())) for a in root.findall('.//DataArray')}
 assert all(math.isfinite(x) for f in fields.values() for x in f)
 return fields
def log(n):return Path('final',n,'run.log').read_text()
def err(a,b):assert len(a)==len(b)==825;return max(abs(x-y) for x,y in zip(a,b))
for n in 'plain ilw prio reverse dependency plainWall ilwWall sst'.split():
 s=log(n);assert s.count('op=time.commit\n')==2
 if n=='sst':
  for t in range(3):
   for k,v in read(n,t).items():
    if k and not k.startswith('BC'):print(n,t,k,min(v),max(v))
  for step in (0,1):
   ops=[l.split('op=')[1] for l in s.splitlines() if '[SF PLAN]' in l and f'step={step} ' in l]
   pos=[next(i for i,v in enumerate(ops) if key in v) for key in ['sst.viscosity','sst.effectiveViscosity','cell.advance','pressure.solve','sst.iterate.k','sst.iterate.omega','time.commit']]
   assert sorted(pos)==pos and pos[3]<max(i for i,v in enumerate(ops) if 'pressure.correction.commit' in v)<pos[4]
  continue
 if n=='dependency':assert re.findall(r'op=affine.solve@5:calc(.)',s)==['A','B']*8
 order=re.findall(r'op=scalar.stage.rhs@\d+:advance.(\w+)',s)
 assert order==(['salt','dye'] if n in ['prio','dependency'] else ['dye','salt'])*8
 for k in ['dye','salt']:
  ref='plainWall' if n.endswith('Wall') else 'plain'
  dif=max(err(read(n,t)[k],read(ref,t)[k]) for t in range(3))
  print(n,k,dif,read(n,2)[k][:2])
  assert dif<1e-12
for n in ('plain','ilw','plainWall','ilwWall','prio','reverse','dependency'):
 times=[float(v) for v in re.findall(r'\[SF SCALAR stage\] target=dye .*? time=(\S+)',log(n))]
 assert len(times)==8 and all(abs(x-y)<1e-15 for x,y in zip(times,[0,.00025,.00025,.0005,.0005,.00075,.00075,.001]))
 for k,D in [('dye',.03),('salt',.08)]:
  def rhs(x):
   b=[D*1024*(l-2*m+r) for l,m,r in zip(x,x[1:],x[2:])]
   return [0]+b+[0]
  def add(x,v,c):return [a+c*.0005*b for a,b in zip(x,v)]
  x=read(n,0)[k][:33]
  x[0]=1 if k=='dye' else x[0]
  for t in (1,2):
   a=rhs(x);b=rhs(add(x,a,.5));c=rhs(add(x,b,.5));d=rhs(add(x,c,1))
   x=add(x,[i+2*j+2*l+m for i,j,l,m in zip(a,b,c,d)],1/6)
   delta=err(x*25,read(n,t)[k]);assert delta<1e-12,(n,k,t,delta)
   print('independent RK4',n,k,t,delta)
