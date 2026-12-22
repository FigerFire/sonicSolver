"""Build the three independent checks against the selected CLI build. Run inside test/ghost1216."""
from pathlib import Path
import os, shlex, subprocess, sys

base = Path.cwd()
assert base == Path(__file__).resolve().parent
build = (base / '../../build').resolve()
out = Path(sys.argv[1])
assert len(out.parts)==1 and out.name not in ('.','..') and not out.exists()
out.mkdir()
env=dict(os.environ,TMPDIR=str(out.resolve()))
commands=subprocess.check_output(['ninja','-C',str(build),'-t','commands','sonicSolver'],text=True,env=env).splitlines()
line=next(x for x in commands if ' -c ' in x and x.endswith('/SF_flowOperations.cpp'))
compiler=shlex.split(line)
flags=compiler[:compiler.index('-MD')]
link=shlex.split(commands[-1])
libraries=[str(build/x) if x.startswith('lib/') else x for x in link[link.index('sonicSolver')+1:link.index('&&',2)]]
for name in sys.argv[2:] or ['wallKernel','section','operators','surface']:
    assert name in ['wallKernel','section','operators','surface']
    case=out/name
    (case/'result').mkdir(parents=True)
    binary=case/'check'
    cmd=flags+[name+'.cpp','-o',str(binary)]+libraries
    (case/'build.txt').write_text(shlex.join(cmd)+'\n')
    with (case/'build.log').open('w') as log:
        subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,env=env,check=True)
    with (case/'result/metrics.txt').open('w') as log, (case/'errors.log').open('w') as errors:
        subprocess.run(['./check'],cwd=case,stdout=log,stderr=errors,env=env,check=True)
    print(name, 'passed')
