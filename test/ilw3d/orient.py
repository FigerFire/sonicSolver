"""Locate the first departure from x-reflection in the stored channel checkpoints."""
from pathlib import Path
import numpy as np
import sys
a=Path(sys.argv[1])/'ductMean/result/checkpoints'
b=Path(sys.argv[2])/'ductReverse/result/checkpoints'
sign=np.array([1,-1,1,1,1])
def read(d,n):
    return np.loadtxt(next(d.glob(f'flow-*-{n}-*.csv')),delimiter=',',skiprows=2)
def compare(tag,x,y):
    err=abs(x-y)
    print(tag,np.max(err,axis=(0,1,2)),tuple(map(int,np.unravel_index(err.argmax(),err.shape))))
for n in [0,1,2,10,18,26]:
    def values(d):
        return read(d,n)[:,9:].reshape((11,13,25,5) if not n else (17,19,31,5))
    x,y=values(a),values(b)[:,:,::-1]*sign
    compare(f'Q {n}',x,y)
    if n:compare('Q physical',x[3:-3,3:-3,3:-3],y[3:-3,3:-3,3:-3])
    if n<2:continue
    for axis in range(3):
        def flux(d):
            f=read(d,n+1)
            return f[f[:,0]==axis,4:].reshape(11,13,25,5)
        x,y=flux(a),flux(b)
        if axis==0:compare('F0',x[:,:,:-1],-y[:,:,-2::-1]*sign)
        else:compare(f'F{axis}',x,y[:,:,::-1]*sign)
    def res(d):return read(d,n+5)[:,-5:].reshape(9,12,23,5)
    compare('R',res(a),res(b)[:,:,::-1]*sign)
