"""Reproduce the two passage conversions and the independent channel inputs."""
from pathlib import Path
import math, json, shutil, subprocess, re, sys
base=Path('../periodic')
exe=Path('../../build/sonicSolver')
def create_mesh(d):
    with (d/'createMesh.log').open('w') as f:
        subprocess.run([exe,'createMesh',d/'mesh/generation.yaml',d/'mesh/mesh.sfm'],
                       stdout=f,stderr=subprocess.STDOUT,check=True)

def template(name,source):
    d=root/name
    shutil.copytree(base/source,d,ignore=shutil.ignore_patterns('._*','result','*.log','*.txt','*.vts','*.vtm'))
    (d/'result').mkdir()
    if source!='uniform' and not (d/'mesh/mesh.sfm').is_file():
        create_mesh(d)
    return d

def gas(d):
    p=d/'models/thermoDynamics.yaml'
    p.write_text(re.sub(r'    mu: .*','    As: 1.512e-6\n    Ts: 120',p.read_text().replace('transport: const','transport: sutherland')))
def coupled(d,left,right):
    path=d/'fields/boundaries.yaml'
    text=path.read_text()
    scalar=text[text.index('\nk:'):] if '\nk:' in text else '\n'
    path.write_text(f'''SonicFile: {{object: fields, type: boundaries}}
U:
  frontBack: empty
rho:
  frontBack: empty
p:
  Left: {{{left}}}
  Right: {{{right}}}
  frontBack: empty'''+scalar)
def blades():
    for name in ['subsonicCascade','transonicCascade']:
        template('original_'+name,name)
        d=template(name,name)
        if name=='transonicCascade':
            gas(d)
            coupled(d,'type: totalInlet, totalPressure: 115000, totalTemperature: 296.17, direction: [0.574648212, 0.8184, 0]',
                    'type: staticPressureOutlet, pressure: 100000')
        else:
            coupled(d,'type: totalInlet, totalPressure: 120000, totalTemperature: 304.975, direction: [0.5, 0.86605, 0]',
                    'type: nonReflectingOutlet, referenceTemperature: 288.15, referenceNormalVelocity: 90')

def channel(name,T,pulse):
    d=template(name,'uniform')
    n=128 if pulse else 16
    h=1/n if pulse else 1.e-3
    m=8
    mesh=d/'mesh/generation.yaml'
    data=json.loads(mesh.read_text())
    data['vertices']=[[x,y,z] for z in [0,h] for x,y in [(0,0),(n*h,0),(n*h,m*h),(0,m*h)]]
    data['blocks'][0]['cells']=[n,m,1]
    mesh.write_text(json.dumps(data,indent=2))
    p=d/'mesh/mesh.yaml'
    p.write_text(p.read_text().replace('length: 1.0',f'length: {m*h}'))
    create_mesh(d)
    for p in (d/'solvers/runtime.yaml',d/'case.yaml'):
        text=p.read_text().replace('uniform',name)
        if pulse:
            text=text.replace('endStep: 3','endStep: 560').replace('CFL: 0.2','CFL: 0.45').replace('writeInterval: 1','writeInterval: 40')
        p.write_text(text)
    R=287.697668448209
    g=1007/(1007-R)
    a=math.sqrt(g*R*T)
    t0=T+40**2/(2*1007)
    pressure=100000 if pulse else 100
    p0=pressure*(t0/T)**(1007/R)
    left=f'type: totalInlet, totalPressure: {p0}, totalTemperature: {t0}, direction: [1, 0, 0]'
    right=f'type: staticPressureOutlet, pressure: {pressure}'
    if name=='outgoing':right='type: nonReflectingOutlet, referenceTemperature: 300, referenceNormalVelocity: 40'
    coupled(d,left,right)
    if not pulse:gas(d)
    states={'U':[[40,0,0]],'p':[pressure],'rho':[pressure/(R*T)]}
    if pulse:
        with (d/'mesh/mesh.sfm').open('a') as f:
            for i in range(n+1):
                ids=[(k*(m+1)+j)*(n+1)+i for k in range(2) for j in range(m+1)]
                print(f'col{i} {len(ids)}',file=f)
                print(*ids,file=f)
                r=1+1e-3*math.exp(-((i*h-.55)/.045)**2)
                states['p'].append(100000*r)
                states['rho'].append(states['rho'][0]*r**(1/g))
                states['U'].append([40+2*a/(g-1)*(r**((g-1)/(2*g))-1),0,0])
    with (d/'fields/internalField.yaml').open('w') as f:
        print('SonicFile: {object: fields, type: internalField}',file=f)
        for key,vals in states.items():
            print(f'{key}:\n  {"default" if pulse else "uniform"}: {vals[0]}',file=f)
            for i,value in enumerate(vals[1:]):print(f'  col{i}: {value}',file=f)
if __name__=='__main__':
    root=Path(sys.argv[1] if len(sys.argv)>1 else 'replay')
    if root.parent!=Path('.') or root.name in ('','.','..'):
        raise ValueError('Specify a new subdirectory under test/characteristic')
    root.mkdir()
    blades()
    for T in (200,300,900):channel(f'viscosity{T}',T,False)
    for name in ['static','outgoing']:channel(name,300,True)
