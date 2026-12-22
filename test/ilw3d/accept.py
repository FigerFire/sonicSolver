"""Reproduce the specified serial acceptance cases. Usage: python3 -B accept.py NEW_PREFIX"""
from pathlib import Path
import re
import subprocess
import sys

assert Path.cwd()==Path(__file__).resolve().parent
if not __debug__: raise RuntimeError("Run checks without -O")
if len(sys.argv)!=2 or not re.fullmatch('[a-zA-Z][a-zA-Z0-9_-]*',sys.argv[1]):
    raise SystemExit('Specify an unused alphanumeric group prefix')
prefix=sys.argv[1]
opened,wall,kernel=(prefix+tag for tag in ('Open','Walls','Kernels'))
flow=['ductMean','ductReverse','ductY','ductZ','ductEuler','ductSSP','ductStatic','ductThree','ductSeven',
      'ductNine','badNormal','badTangent','badEdge','badTime','badPair','badExit','badConflict','badDirection',
      'badMethod','badLaw','badSource','original_subsonicCascade','original_transonicCascade','subsonicCascade',
      'transonicCascade','meanILW_subsonicCascade','meanILW_transonicCascade','static','outgoing','meanPulse',
      'outgoingILW','meanPulseILW','limit','biasFree','bias','biasILW']
solids=['sheetOccluded','sheetEdge','sphereOccluded','sphereDuct','sheet','sphere','sphereFine','sphereSparse','sheetClosed','sheetOrder',
        'sheetThin','sheetCentral','sheetVariable']
steps=[
    (opened,'cases.py',opened,*flow),
    (wall,'immersed.py',wall,*solids),
    (kernel,'local.py',kernel,'open','walls','stencil','jets','bound','translated'),
    (prefix+'Review','review.py',opened,wall),
    (prefix+'Rates','convergence.py',kernel,kernel),
    (prefix+'Mirror','orient.py',opened,opened)]
if any(Path(x).exists() for x in (opened,wall,kernel)) or any(Path(t+'.log').exists() for t,*_ in steps):
    raise FileExistsError('Refusing to overwrite previous cases or logs. Choose another prefix.')
for log,script,*args in steps:
    command=[sys.executable,'-B','-u',script,*args]
    print(' '.join(command),'>',log+'.log',flush=True)
    with Path(log+'.log').open('x') as out:
        subprocess.run(command,stdout=out,stderr=subprocess.STDOUT,check=True)
review=Path(prefix+'Review.log').read_text()
assert review.count(' steps ')==29 and review.count(' rejected ')==20
for name in flow+solids:
    case=Path(opened if name in flow else wall)/name
    if not (case/'result/metrics.tsv').exists():continue
    report=(case/'run.log').read_text()
    for patch,order in re.findall(r'(Left|Right): \{method: ILW, order: (\d+)\}',(case/'solvers/numerics.yaml').read_text()):
        assert f'Exterior boundary patch: {patch} ILW order={order}' in report
        assert re.search(fr'{patch} characteristic .* ILW order={order} normalSamples={int(order)*2}',report)
print('29 completed, 20 rejected for the intended reason. Local criteria passed.',flush=True)
