"""Replay only the selected short runs with a fresh destination and compare output bytes."""
from pathlib import Path
import filecmp,hashlib,shutil,subprocess,sys
exe=Path('../../build/sonicSolver')
dest=Path(sys.argv[1])
dest.mkdir()
print('sonicSolver sha256',hashlib.sha256(exe.read_bytes()).hexdigest(),flush=True)
for name in ['uniform','advection','invalid','subsonicCascade','transonicCascade','wing']:
    case=dest/name
    shutil.copytree(name,case,ignore=shutil.ignore_patterns('._*','result','*.log','*.txt','*.vts','*.vtm'))
    (case/'result').mkdir()
    with (case/'run.log').open('w') as log:
        proc=subprocess.run(['caffeinate','-i',exe,case],stdout=log,stderr=subprocess.STDOUT)
    print(case,proc.returncode,flush=True)
    if name=='invalid':
        assert proc.returncode!=0 and 'Periodic translation requires matching uniform straight grid lines' in (case/'run.log').read_text()
        assert not list((case/'result').glob('*.vts'))
        continue
    assert proc.returncode==0
    before=Path(name)/'result'
    files=sorted(f for f in before.iterdir() if f.suffix in ('.vts','.pvd') and not f.name.startswith('.'))
    assert len(files)==(6 if name=='advection' else 5)
    for f in files:
        assert filecmp.cmp(f,case/'result'/f.name,shallow=False),f
    print(len(files),'VTS/PVD files identical',flush=True)
