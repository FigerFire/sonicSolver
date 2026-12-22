from pathlib import Path
import shutil,json
def clone(name,src):
 p=Path(name);shutil.copytree(Path('../acceptance1213')/src,p,ignore=shutil.ignore_patterns('result','*.log'));return p
def update(p,n,**kw):
 f=p/(n+'.yaml');d=json.loads(f.read_text());d.update(kw);f.write_text(json.dumps(d,indent=2))
if __name__=='__main__':
 p=clone('longSST','final/sst');update(p,'solvers/runtime',endTime=1.0,endStep=10000,maxDeltaT=.0001,writeInterval=500)
