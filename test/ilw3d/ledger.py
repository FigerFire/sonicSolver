"""Assemble the original development records. Requires the retained pilot directories."""
from pathlib import Path
import re
import sys
import xml.etree.ElementTree as ET
from statistics import median
from convergence import rate, series
from review import times_re, digest

assert Path.cwd()==Path(__file__).resolve().parent

def inputs(case):
    files=(list(case.glob('[!.]*.yaml'))+
           [f for sub in ('mesh','models','solvers','fields') for f in (case/sub).glob('[!.]*.yaml')]+
           list((case/'mesh/geometry').glob('[!.]*.stl'))+[case/'mesh/mesh.sfm'])
    return {str(f.relative_to(case)):digest(f) for f in files if f.is_file()}

def historical():
    groups='pilot openPilot ductPilot ibNegative ibPilot sheetPilot anchorPilot channel reflect traceOff cache cascade acoustic immersed ducts passages waves solid invalidWall offsetWall channel3d cascade3d acoustic3d walls3d joint3d'.split()
    for group in groups:
        root=Path(group)
        print(group,Path(group+'.log').read_text().splitlines()[0])
        for log in sorted(root.glob('*/run.log')):
            case=log.parent
            config=inputs(case)
            base=next(Path(g)/case.name for g in ('finalOpen','finalWalls') if (Path(g)/case.name).exists())
            other=inputs(base)
            diffs=[n for n in sorted(set(config)|set(other)) if config.get(n)!=other.get(n)]
            data=log.read_text()
            steps=re.findall(times_re,data)
            frames=sorted((case/'result').glob('[!.]*.vts'))
            if steps:
                entries=ET.parse(next((case/'result').glob('[!.]*.pvd'))).findall('.//DataSet')
                time=entries[-1].get('timestep')
                assert len(frames)==len(entries)
            else: time='0'
            print(' ',case,'steps',len(steps),'t',time,'frames',len(frames),'inputs vs',base,','.join(diffs) or 'identical')
            if not steps:
                print('    ',data.splitlines()[-1])
            if group in ('channel3d','cascade3d','acoustic3d','walls3d','joint3d'):
                assert not diffs
                assert steps==re.findall(times_re,(base/'run.log').read_text())
                vts=sorted((base/'result').glob('[!.]*.vts'))
                assert len(vts)==len(frames)
                files=frames+list((case/'result').glob('[!.]*.pvd'))
                for f in files:assert digest(f)==digest(base/'result'/f.name),(f,base)
                if files:print('   identical output hashes',len(files),'and dt/time')
    print('Local variants: executable, final measured row count and run status')
    groups='mmsPilot mmsWave wallBase wallQR stencilPilot refinement defect kernels math stlMMS stlFull graded beforeJets projected offset refined relative analytic'.split()
    for group in groups:
        log=Path(group+'.log').read_text()
        for case,sha in re.findall(r'(\w+) SHA256 ([a-z0-9]+)',log):
            d=Path(group)/case
            lines=(d/'result/metrics.txt').read_text().splitlines()
            count=sum(line.startswith(('law ','sphere ','bound ','jet ')) for line in lines)
            print(d,sha,count,'finished' if case+' passed' in log else 'failed')
            if (d/'errors.log').stat().st_size: print((d/'errors.log').read_text()[-400:])
    a,b=[series(Path(p),'walls') for p in ['wallBase','wallQR']]
    for name,value in [('before',a),('compressed',b)]:
        print(name,'r5 median(s)',median(x['seconds'] for k,seq in value.items() if k[1]==5 for x in seq))
    for label in ('U','p','T','max','gain','C','repro'):
        print('max abs change in metric',label,max(abs(x[label]-y[label]) for k in a for x,y in zip(a[k],b[k])))

def final():
    print('case, then per-frame metrics on unique fluid nodes')
    n=0
    for root in ('finalOpen','finalWalls'):
        for data in sorted(Path(root).glob('*/result/metrics.tsv')):
            print(data.parent.parent)
            print(data.read_text(),end='')
            n+=1
    assert n==29

def local():
    print(Path('finalKernels.log').read_text())
    for name in ('open','walls','stencil','jets','bound','translated'):
        path=Path('finalKernels')/name/'result/metrics.txt'
        print(path)
        print(path.read_text())
    for path in ('beforeJets/jets','graded/bound','offset/bound','refined/translated','refined/bound',
                 'stencilPilot/stencil','refinement/stencil','mmsPilot/open','mmsWave/open'):
        print(path)
        for line in (Path(path)/'result/metrics.txt').read_text().splitlines():
            if line.startswith(('jet ','bound ','sphere ','law ')) and (' r 5 ' in line or ' order 9 ' in line):
                print(line)

def visibility():
    """Reconcile the archived and current builds, including all available stage checkpoints."""
    for label in ('final','validated'):
        print(label,Path(label+'Open.log').read_text().splitlines()[0])
        assert Path(label+'Open.log').read_text().splitlines()[0]==Path(label+'Walls.log').read_text().splitlines()[0]
    count=outputs=checkpoints=0
    for suffix in ('Open','Walls'):
        for log in sorted(Path('final'+suffix).glob('*/run.log')):
            a,b=log.parent,Path('validated'+suffix)/log.parent.name
            assert inputs(a)==inputs(b), b
            times=re.findall(times_re,log.read_text())
            assert times==re.findall(times_re,(b/'run.log').read_text()), b
            def result(d):
                return {p.name:digest(p) for ext in ('.pvd','.vts') for p in (d/'result').glob('[!.]*'+ext)}
            def stages(d):
                return {p.name.split('-',2)[2]:digest(p) for p in (d/'result/checkpoints').glob('flow-*.csv')}
            events,files=stages(a),result(a)
            assert events==stages(b) and files==result(b),b
            if times:
                assert digest(a/'result/metrics.tsv')==digest(b/'result/metrics.tsv')
            count+=1
            outputs+=len(files)
            checkpoints+=len(events)
            print(b,'same inputs, time and dt for',len(times),'steps, identical VTS/PVD',len(files),'stage CSV',len(events))
    assert (count,outputs)==(47,283) and checkpoints>0
    print('unchanged cases',count,'identical VTS/PVD',outputs,'identical stage CSV',checkpoints)
    for root,name,reason in [('visibilityBefore','sheetOccluded','normal'),('edgeBefore','sheetEdge','tangent')]:
        a,b=Path(root)/name,Path('validatedWalls')/name
        assert inputs(a)==inputs(b)
        print(name,'identical inputs')
        for folder in (a,b):
            log=(folder/'run.log').read_text()
            print(folder,Path(str(folder.parent)+'.log').read_text().splitlines()[0])
            assert 'IBM solid cells (including exact wall nodes): 0' in log
            times=re.findall(times_re,log)
            for line in log.splitlines():
                if line.startswith(('[SF] IBM solid','[SF] IBM disconnected','[SF] Step time:','[SF] Fatal:')):
                    print(' ',line)
            if folder==a:
                assert len(times)==3
            else:
                assert not times and 'Left: wall cuts characteristic '+reason in log
                assert not list((folder/'result').glob('[!.]*.vts'))
    for case in ('open','walls','stencil','jets','bound','translated'):
        def rows(label):
            path=Path(label+'Kernels')/case/'result/metrics.txt'
            return [x.split(' seconds ')[0].split(' Ux ')[0] for x in path.read_text().splitlines()
                    if x.startswith(('law ','sphere ','bound ','jet '))]
        archived=rows('final')
        assert archived and archived==rows('validated'),case
        print(case,'identical numerical rows',len(archived))

def precision():
    """Measure loss from translating and restoring only the STL vertices."""
    import numpy as np
    def vertices(path):
        return np.array([s.split()[1:] for s in path.read_text().splitlines() if s.startswith('vertex ')],float)
    print(Path('precision.log').read_text())
    print(Path('validatedKernels.log').read_text())
    source=Path('validatedKernels')
    for case,root in [('bound',source),('translated',source),('roundtrip',Path('precision'))]:
        data=series(root,case)[1,5]
        assert len(data)==5 and all(x['slots']==63 for x in data)
        print(root/case)
        for d in data:
            print(' '.join(str(v) for pair in d.items() for v in pair))
            assert d['ghost']==max(d[k] for k in ('Ux','Uy','Uz','p','T'))
        print('last ghost and residual rates',rate(data,'ghost'),rate(data,'residual'))
        assert rate(data,'residual')>4.65
    for mesh in sorted(Path('precision/roundtrip/result').glob('sphere-*.stl')):
        raw=vertices(source/'bound/result'/mesh.name)
        restored=vertices(mesh)
        moved=vertices(source/'translated/result'/mesh.name)
        assert np.array_equal(moved,raw+np.array([2.4,3.,-1.6]))
        assert np.array_equal(restored,moved-np.array([2.4,3.,-1.6]))
        print(mesh.name,'max componentwise vertex change after round-trip',np.max(abs(raw-restored),axis=0))

if __name__=='__main__':
    {'historical':historical,'frames':final,'local':local,'visibility':visibility,'precision':precision}[sys.argv[1]]()
