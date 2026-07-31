"""Standalone TMP/ fixture generator for testing pdesolvertest.py without CC3D.

Run in place (foldername.dat holds an absolute path): `python3 make_fixture.py`, then
`python3 pdesolvertest.py` or `mpirun -np 2 python3 pdesolvertest.py`.
"""
import os
from fipy import Grid2D, CellVariable, dump
import Parameters as p

TMP = os.path.join(os.path.abspath('.'), 'TMP')
os.makedirs(TMP, exist_ok=True)

mesh = Grid2D(dx=p.dx, dy=p.dy, nx=p.nx, ny=p.ny)
dump.write(mesh, os.path.join(TMP, 'mesh.dat'))

# 5 signal fields, all zero (fresh-run initial state)
for name in ('signal_mmp', 'signal_pdgf', 'signal_ai', 'signal_pi', 'signal_damps'):
    dump.write(CellVariable(mesh=mesh, value=0.0), os.path.join(TMP, name + '.dat'))

interval_scale = p.secretion_interval / p.fipy_interval
mac_weight = p.cells_per_agent / p.Mac_TarVol / interval_scale
myo_weight = p.cells_per_agent / p.Myofib_TarVol / interval_scale
dead_weight = p.cells_per_agent / p.Mac_TarVol / interval_scale 

spots = {
    'cellpresentm1':   ([( 60,  60), ( 90, 110), (130,  70)], mac_weight),
    'cellpresentm2':   ([( 70, 130), (110,  90), (150, 150)], mac_weight),
    'cellpresentmyo':  ([( 80,  80), (120, 120)],             myo_weight),
    'cellpresentdead': ([( 50, 150), (150,  50)],             dead_weight),
}
for name, (coords, w) in spots.items():
    cv = CellVariable(mesh=mesh, value=0.0)
    for x, y in coords:
        cv.value[x + y * p.nx] = w
    dump.write(cv, os.path.join(TMP, name + '.dat'))

dump.write(os.path.abspath('.'), 'foldername.dat')

print(f"Fixture written: {TMP}")
print(f"  mesh {p.nx}x{p.ny}, 5 signals (zero), presence weights "
      f"mac={mac_weight:.4g} myo={myo_weight:.4g} dead={dead_weight:.4g}")
print("Now run:  python3 pdesolvertest.py   (or)   mpirun -np 2 python3 pdesolvertest.py")
