"""Use the production C++ flags and libraries for independent kernel checks."""
import hashlib
import os
from pathlib import Path
import shlex
import subprocess
import sys

assert Path.cwd()==Path(__file__).resolve().parent
build=(Path('../../build')).resolve()
out=Path(sys.argv[1])
assert len(out.parts)==1 and out.name not in ('.','..')
out.mkdir()
env=dict(os.environ,TMPDIR=str(out.resolve()))
commands=subprocess.check_output(['ninja','-C',str(build),'-t','commands','sonicSolver'],text=True,env=env).splitlines()
line=next(x for x in commands if ' -c ' in x and x.endswith('/SF_flowOperations.cpp'))
compiler=shlex.split(line)
flags=compiler[:compiler.index('-MD')]
link=shlex.split(commands[-1])
libraries=[str(build/x) if x.startswith('lib/') else x for x in link[link.index('sonicSolver')+1:link.index('&&',2)]]
for name in sys.argv[2:]:
    assert name in ['open','walls','stencil','bound','jets','translated','roundtrip']
    case=out/name
    (case/'result').mkdir(parents=True)
    binary=case/'check'
    source='bound' if name in ('translated','roundtrip') else name
    cmd=flags+[source+'.cpp','-o',str(binary)]+libraries
    (case/'build.txt').write_text(shlex.join(cmd)+'\n')
    with (case/'build.log').open('w') as log:
        subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,env=env,check=True)
    print(name,'SHA256',hashlib.sha256(binary.read_bytes()).hexdigest(),flush=True)
    with (case/'result/metrics.txt').open('w') as log, (case/'errors.log').open('w') as errors:
        subprocess.run(['./check']+([name] if name!=source else []),cwd=case,stdout=log,stderr=errors,env=env,check=True)
    print(name,'passed',flush=True)
