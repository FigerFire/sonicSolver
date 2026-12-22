"""Audit the accepted second pressure correction, preserving 64-bit GlobalDof keys."""
from pathlib import Path
import math,csv,collections,re
root=Path('pressure')
logs=(root/'run.log').read_text()
print(collections.Counter(re.findall(r'iterations=(\d+), relativeResidual=',logs)))
for step in [0,9999]:
    file,=(root/'result/trace').glob(f'state-{step}-*-accepted-matrix.csv')
    rows=collections.defaultdict(dict)
    b,x={},{}
    with file.open() as stream:
        for i,j,c,r,u in list(csv.reader(stream))[1:]:
            assert j not in rows[i]
            rows[i][j]=float(c)
            b[i],x[i]=float(r),float(u)
    strict=set()
    for i,row in rows.items():
        assert row[i]>0 and all(v<0 and rows[j][i]==v for j,v in row.items() if j!=i)
        s=math.fsum(row.values())
        assert s>=-1e-20
        if s>1e-20: strict.add(i)
    anchors=len(strict)
    while True:
        grown=strict.union(*(rows[i] for i in strict))
        if grown==strict: break
        strict=grown
    assert len(strict)==len(rows)>0
    norm=math.hypot(*b.values())
    residual=math.hypot(*(b[i]-math.fsum(v*x[j] for j,v in row.items()) for i,row in rows.items()))
    print(step,len(rows),anchors,norm,residual,residual/norm,max(map(abs,x.values())))
    assert residual<=1e-12
