"""Generate periodic constant-flow, translated entropy wave and invalid pairing inputs."""
import json, math, re, shutil, subprocess
from pathlib import Path
src=Path('../openfoam2D/threeElementWing')
for name in ['uniform','advection','invalid']:
    d=Path(name)
    d.mkdir()
    for folder in ('mesh','models','result'):
        (d/folder).mkdir()
    for folder in ('fields','solvers'):
        shutil.copytree(src/folder,d/folder,ignore=shutil.ignore_patterns('._*'))
    def rewrite(path,*changes):
        p=d/path
        text=p.read_text()
        for pattern,value in changes:text=re.sub(pattern,value,text)
        p.write_text(text)
    shutil.copy(src/'case.yaml',d)
    rewrite('case.yaml',('threeElementWing',name))
    shutil.copy(src/'models/thermoDynamics.yaml',d/'models')
    (d/'models/models.yaml').write_text('''SonicFile: {object: models, type: registry}
thermoDynamics: {type: thermoDynamics, file: models/thermoDynamics.yaml}
''')
    mesh=json.loads((src/'mesh/generation.yaml').read_text())
    mesh['vertices']=[[x,y,z] for z in [0,1/64] for x,y in [(0,0),(.25,0),(.25,1),(0,1)]]
    mesh['blocks'][0]['cells']=[16,64,1]
    (d/'mesh/generation.yaml').write_text(json.dumps(mesh,indent=2))
    length=1.1 if name=='invalid' else 1.0
    (d/'mesh/mesh.yaml').write_text((src/'mesh/mesh.yaml').read_text()+
        f'\nperiodic: {{axis: y, lower: Bottom, upper: Top, length: {length}}}\n')
    with (d/'createMesh.log').open('w') as log:
        subprocess.run(['../../build/sonicSolver','createMesh',d/'mesh/generation.yaml',d/'mesh/mesh.sfm'],
                       check=True,stdout=log,stderr=subprocess.STDOUT)
    rewrite('fields/fields.yaml',('(?ms)^k:.*?(?=^p:)',''),('(?ms)^omega:.*?(?=^internalField:)',''))
    bc='SonicFile: {object: fields, type: boundaries}\n'
    for field in ('U','p','rho'):
        bc+=field+':\n  Left: zeroGradient\n  Right: zeroGradient\n  frontBack: empty\n'
    (d/'fields/boundaries.yaml').write_text(bc)
    init='SonicFile: {object: fields, type: internalField}\nU: {uniform: [0, 160, 0]}\np: {uniform: 100000}\nrho:\n'
    wave=name=='advection'
    if wave:
        init+='  default: 1.2\n'
        with (d/'mesh/mesh.sfm').open('a') as f:
            for j in range(65):
                ids=[(k*65+j)*17+i for k in range(2) for i in range(17)]
                print(f'row{j} {len(ids)}',file=f)
                print(*ids,file=f)
                init+=f'  row{j}: {1.2+.03*math.cos(2*math.pi*((j%64)-60)/64)}\n'
    else:init+='  uniform: 1.2\n'
    (d/'fields/internalField.yaml').write_text(init)
    rewrite('solvers/runtime.yaml',('threeElementWing',name),('endTime: .*','endTime: 0.01\nendStep: '+('128' if wave else '3')),
            ('maxDeltaT: .*','maxDeltaT: 1e-5'),('writeControl: .*','writeControl: timeStep'),
            ('writeInterval: .*','writeInterval: '+('32' if wave else '1')))
