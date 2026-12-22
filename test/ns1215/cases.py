from pathlib import Path
import shutil,subprocess
for name in ['reject','cylinder']:
    p=Path(name)
    shutil.copytree('../IBM/cylinderFlowViscousGhost',p,ignore=shutil.ignore_patterns('result','*.log','._*'))
    if name=='reject':
        f=p/'solvers/numerics.yaml'
        f.write_text(f.read_text().replace('CENTRAL2','CENTRAL6'))
    with (p/'run.log').open('w') as log:
        rc=subprocess.call(['../../build/sonicSolver','run',name],stdout=log,stderr=subprocess.STDOUT)
    if name=='reject':
        assert rc and 'CENTRAL2' in (p/'run.log').read_text()
    else:
        assert not rc
        for f in (p/'result').glob('cylinderFlow*.vts'):
            assert f.read_bytes()==(Path('../ilw1215/cylinder/result')/f.name).read_bytes()
