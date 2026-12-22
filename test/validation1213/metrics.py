from setup import *
from math import *
import xml.etree.ElementTree as ET,re
def read(f):
 a={x.get('Name'):list(map(float,x.text.split())) for x in ET.parse(f).findall('.//DataArray')}
 assert all(isfinite(x) for v in a.values() for x in v)
 xyz=a.pop(None)
 return list(zip(xyz[::3],xyz[1::3],xyz[2::3])),a
for name in ['plain','ilw']:
 for var,D in [('dye',.03),('salt',.08)]:
  last=None
  for n in (16,32,64,128):
   f=Path(name+str(n),'result','nativePair_000200.vts')
   pts,a=read(f)
   assert len(pts)==25*(n+1)
   errors=[abs(q-(1-x+.2*sin(pi*x)*exp(-D*pi*pi*.02) if var=='dye' else 1+.25*cos(pi*x)*exp(-D*pi*pi*.02))) for (x,y,z),q in zip(pts,a[var])]
   e=max(errors)
   print(name,var,n,e,log2(last/e) if last else '-',sqrt(sum(x*x for x in errors)/len(errors)))
   last=e
keys=['rho','p','MomentumX','MomentumY','MomentumZ','TotalEnergyDensity']
for t in (0,10,20):
 for r in (1,2,4):
  d=Path('sod'+str(r)); data={};diff=0;count=0
  ts=re.findall('Step time: time=(.*)',(d/'run.log').read_text())
  if r==1:times=ts
  assert len(ts)==20 and times==ts
  for f in (d/'result').glob('seed_%06d*.vts'%t):
   pts,a=read(f)
   for i,pt in enumerate(pts):
    v=[a[k][i] for k in keys]
    if pt in data:
     count+=1;diff=max(diff,max(abs(x-y) for x,y in zip(v,data[pt])))
    data[pt]=v
  if r==1:base=data
  assert base.keys()==data.keys() and len(data)==2222
  print('Sod',t,r,count,diff,[max(abs(base[k][i]-data[k][i]) for k in data) for i in range(6)])
  if r==1:print('range',[(min(x),max(x),sum(x)) for x in zip(*data.values())])
s=Path('longSST/run.log').read_text()
print('SST steps',s.count('Step time:'),s.count('reason=converged'),s.count('accepted=1'))
for f in sorted(Path('longSST/result').glob('Poiseuille_*.vts')):
 pts,a=read(f)
 print(f.stem,*[(min(a[k]),max(a[k])) for k in ('k','omega','TurbulentViscosity','p')],max(a['U'][::3]))
for case in ('longSST','laminar'):
 files=sorted(Path(case,'result').glob('Poiseuille_*.vts'))
 assert len(files)==21 and Path(case,'run.log').read_text().count('Step time:')==10000
 for f in files:
  pts,a=read(f)
  if case=='longSST':continue
  t=int(f.stem.split('_')[-1])*1e-4
  def exact(y):
   z=y+.5
   return .5*z*(1-z)-sum(4/(m*pi)**3*exp(-.1*(m*pi)**2*t)*sin(m*pi*z) for m in range(1,40,2)) if t else 0
  err=[abs(u-exact(y)) for (x,y,z),u in zip(pts,a['U'][::3]) if abs(x)<1e-10]
  assert len(err)==34
  print('laminar',t,max(a['U'][::3]),exact(0),max(err),sqrt(sum(e*e for e in err)/len(err)))
