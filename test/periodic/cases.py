"""Generate single-passage controls separately from the original finite rows."""
import json
from pathlib import Path
import re
import shutil
import sys
root=Path(__file__).resolve().parent
src=root.parent/'openfoam2D'
sys.path.insert(0,str(src))
from convert import extrude

def short(case):
    runtime=case/'solvers/runtime.yaml'
    text=runtime.read_text().replace('startTime: 0','startTime: 0\nendStep: 3')
    text=re.sub('writeControl: .*','writeControl: timeStep',text)
    runtime.write_text(re.sub('writeInterval: .*','writeInterval: 1',text))

def passage(name,lower,ny):
    source=src/name
    case=root/name
    case.mkdir()
    for folder in ('solvers','fields','models'):
        shutil.copytree(source/folder,case/folder,ignore=shutil.ignore_patterns('._*'))
    shutil.copy(source/'case.yaml',case)
    (case/'mesh/geometry').mkdir(parents=True)
    (case/'result').mkdir()
    data=json.loads((source/'profiles.json').read_text())
    pitch=data['pitch']
    mesh=json.loads((source/'mesh/generation.yaml').read_text())
    vertices=mesh['vertices']
    for i,v in enumerate(vertices):
        v[1]=lower+(pitch if i%4 in (2,3) else 0)
    mesh['blocks'][0]['cells'][1]=ny
    extrude(case/'mesh/geometry/profiles.stl',data['profiles'],4*vertices[4][2])
    (case/'mesh/generation.yaml').write_text(json.dumps(mesh,indent=2))
    (case/'mesh/mesh.yaml').write_text((source/'mesh/mesh.yaml').read_text()+
        f'\nperiodic: {{axis: y, lower: Bottom, upper: Top, length: {pitch}}}\n')
    bc=case/'fields/boundaries.yaml'
    bc.write_text(re.sub('(?m)^  (Top|Bottom): .*\n','',bc.read_text()))
    with (case/'solvers/solvers.yaml').open('a') as f:
        print('\nwallDistance: {type: wallDistance, file: solvers/wallDistance.yaml}',file=f)
    (case/'solvers/wallDistance.yaml').write_text('''SonicFile: {object: solver, type: wallDistance}
method: fastSweeping
sources: [immersedWalls]
fastSweeping: {exactBand: 3, tolerance: 1e-10, maxIterations: 64}
''')
    short(case)

if __name__=='__main__':
    passage('subsonicCascade',-.0294,74)
    passage('transonicCascade',-.02015,68)
