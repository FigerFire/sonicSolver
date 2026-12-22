"""Run from the case directory after three steps. Sums are nodal, not volume integrals."""
from pathlib import Path
import xml.etree.ElementTree as ET
import numpy as np

for step in range(4):
    path = Path(f'result/impellerWall_{step:06}.vts')
    arrays = {a.get('Name'): np.fromstring(a.text, sep=' ')
              for a in ET.parse(path).iter('DataArray')}
    fluid = arrays['IBMCellType'] == 0
    assert fluid.sum() == 43974
    assert all(np.isfinite(v).all() for v in arrays.values())
    x, y, z = arrays[None].reshape(-1, 3)[fluid].T
    u = arrays['U'].reshape(-1, 3)[fluid]
    speed = np.linalg.norm(u, axis=1)
    rho, p = [arrays[k][fluid] for k in ('rho', 'p')]
    assert min(rho.min(), p.min()) > 0
    ly = np.sum(rho * (z*u[:,0] - x*u[:,2]))
    if step:
        assert speed.max() > 0 and ly > 0
    print(step, 'rho', rho.min(), rho.max(), 'p', p.min(), p.max(),
          'maxSpeed', speed.max(), 'L2(U)', np.linalg.norm(speed), 'sumLy', ly)
    print('sum(rho,Mx,My,Mz,E)', *[arrays[k][fluid].sum() for k in
          ('rho','MomentumX','MomentumY','MomentumZ','TotalEnergyDensity')])
    old = Path('trial1') / path
    if old.exists():
        print('same VTS as trial1', old.read_bytes() == path.read_bytes())
