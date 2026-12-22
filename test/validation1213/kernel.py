import json,shlex,subprocess
from pathlib import Path
b=Path('../../build')
c=next(x for x in json.load(open(b/'compile_commands.json')) if x['file'].endswith('/SF_boundaryClosure.cpp'))
a=shlex.split(c['command'])
cmd=a[:a.index('-o')]+['-I'+str(Path(c['file']).parent),'ghost.cpp',str(next(b.rglob('SF_boundaryClosure.cpp.o'))),'-Wl,-dead_strip','-o','ghost']
Path('compile.txt').write_text(shlex.join(cmd))
subprocess.run(cmd,check=True)
