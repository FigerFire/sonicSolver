"""Recompute rates from the measured errors. Run under test/ilw3d after local.py."""
from collections import defaultdict
from pathlib import Path
import math
import sys

assert Path.cwd()==Path(__file__).resolve().parent

def lines(root,case):
    return (root/case/'result/metrics.txt').read_text().splitlines()

def series(root,case):
    results=defaultdict(list)
    for line in lines(root,case):
        if line.startswith(('setup','[SF]')): continue
        fields=line.removeprefix('bound ').split()
        assert len(fields)%2==0
        data={key:float(v) for key,v in zip(fields[::2],fields[1::2])}
        assert all(math.isfinite(x) for x in data.values())
        index=(int(data['law']),int(data['viscous']),int(data['order'])) if case=='open' else (int(data['sphere']),int(data['r']))
        results[index].append(data)
    return dict(results)

def rate(seq,k):
    coarse,fine=seq[-2:]
    assert coarse['h']==2*fine['h'] and fine[k]>0.
    return math.log2(coarse[k]/fine[k])

def check(a,b):
    for root in dict.fromkeys((a,b)):
        assert root.parent==Path('.') and root.name not in ('.','..')
        print((Path(str(root)+'.log')).read_text().strip())
    case='open'
    opened=series(a,case)
    print('open: law viscous r last_h trace_err extension_err final_rate')
    for law in range(3):
        for viscous in range(2):
            for r in (3,5,7,9):
                seq=opened[law,viscous,r]
                assert len(seq)==(3 if r==9 else 5) and seq[-1]['h']==.005
                p=rate(seq,'extension')
                print(law,viscous,r,seq[-1]['h'],seq[-1]['trace'],seq[-1]['extension'],p)
                assert p>r-.35
    wall=series(a,'walls')
    stencil=series(a,'stencil')
    bound=series(b,'bound')
    print('wall: sphere r analytic_ghost_rate analytic_rhs_rate stl_last_h stl_ghost_err stl_ghost_rate stl_rhs_err stl_rhs_rate uncut_rhs_err')
    for sphere in (0,1):
        for r in range(1,6):
            w,s,m=[t[sphere,r] for t in (wall,stencil,bound)]
            assert len(w)==len(s)==5 and len(m)==(7 if r<4 else 5)
            assert all(x['slots']==39 for x in s) and all(x['slots']==63 for x in m)
            assert all(max(x['C'],x['repro'])<1.e-8 for x in w)
            e=m[-1]
            assert e['h']==(.000625 if r<4 else .0025)
            pw,ps,pg,pm=rate(w,'max'),rate(s,'max'),rate(m,'ghost'),rate(m,'residual')
            print(sphere,r,pw,ps,e['h'],e['ghost'],pg,e['residual'],pm,e['uncut'])
            assert pw>r+1.6 and ps>r-.35 and pg>r+1.6 and pm>r-.35 and e['uncut']<e['residual']
    shifted=series(b,'translated')[1,5]
    assert len(shifted)==5 and all(x['slots']==63 for x in shifted)
    print('translated sphere r=5, last h, ghost error/rate, residual error/rate',
          shifted[-1]['h'],shifted[-1]['ghost'],rate(shifted,'ghost'),shifted[-1]['residual'],rate(shifted,'residual'))
    assert rate(shifted,'residual')>4.65
    jets=[line.split() for line in lines(b,'jets') if line.startswith('jet ')]
    assert len(jets)==25
    for v in jets:
        assert int(v[6])==93 and all(math.isfinite(float(x)) for x in v[8:])
    print('scaled geometry coefficient errors, last grid',*jets[-1])
    print('all rate criteria passed')

if __name__=='__main__':
    check(Path(sys.argv[1]),Path(sys.argv[2]))
