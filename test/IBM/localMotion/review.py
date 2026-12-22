"""Run in test/IBM/localMotion after the four solver runs."""
from pathlib import Path
import numpy as np
import re
import runpy

baseline=Path('../motionCycle')
for case in ('stage','step','cover','cycle'):
    root=Path(case)
    current=sorted(root.glob('result/impellerWall_*.vts'))
    old=sorted((baseline/root).glob('result/impellerWall_*.vts'))
    assert len(current)==len(old)==(17 if case=='cycle' else 4)
    for x,y in zip(current,old):
        assert x.name==y.name and x.read_bytes()==y.read_bytes(),x
    log=(root/'run.log').read_text()
    def migrations(s):
        return re.findall('IBM migration t=.*',s)
    assert migrations(log)==migrations((baseline/root/'run.log').read_text())
    rows=re.findall(r'IBM geometry t=(\S+) nearestBVH=(\d+) directProjection=(\d+) seconds=(\S+)',log)
    t,bvh,direct,seconds=np.array(rows,float).T
    assert t[0]==0 and bvh[0]==44649 and np.all(bvh+direct==44649)
    assert len(t)=={'stage':7,'cycle':17}.get(case,4)
    print(case,'identical frames',len(current),'updates',len(t)-1,'BVH',int(sum(bvh[1:])),'project',int(sum(direct[1:])),'reuse %',100*direct[1:].mean()/44649,'init s',seconds[0],'mean update s',seconds[1:].mean())
    print('step-end migration ledger (nodal sums)')
    delta=np.zeros(5)
    for line in migrations(log):
        delta+=np.fromstring(line.split('=')[-1],sep=' ')
        print(line,'cumulative',*delta)
runpy.run_path(str(baseline/'review.py'))
