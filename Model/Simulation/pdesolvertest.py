"""Standalone MPI/PETSc solver spawned by FiPySteppable when use_parallel_solver is True.
Equations are IDENTICAL to pdetest.tester (the in-process path) — keep any equation/coefficient/
sink/source change in sync between the two files.
"""

from fipy import CellVariable, TransientTerm, DiffusionTerm, LinearGMRESSolver, ImplicitSourceTerm
from Parameters import *
from fipy import dump
from mpi4py import MPI
import petsc4py
petsc4py.init()
from petsc4py import PETSc
import os
import gc

comm = MPI.COMM_WORLD
rank = comm.Get_rank()
size = comm.Get_size()

# Locate the run's TMP folder via foldername.dat 
fileDirx = dump.read('foldername.dat')
mesh = dump.read(os.path.join(fileDirx, "TMP", "mesh.dat"))

# Current field values (carry-forward state) + per-voxel secreting-cell footprints
mmp   = dump.read(os.path.join(fileDirx, "TMP", 'signal_mmp.dat'))
pdgf  = dump.read(os.path.join(fileDirx, "TMP", 'signal_pdgf.dat'))
ainf  = dump.read(os.path.join(fileDirx, "TMP", 'signal_ai.dat'))
pinf  = dump.read(os.path.join(fileDirx, "TMP", 'signal_pi.dat'))
damps = dump.read(os.path.join(fileDirx, "TMP", 'signal_damps.dat'))

# Re-wrap every read variable onto the single `mesh` (from mesh.dat) below
cellpresentm1   = dump.read(os.path.join(fileDirx, "TMP", 'cellpresentm1.dat'))
cellpresentm2   = dump.read(os.path.join(fileDirx, "TMP", 'cellpresentm2.dat'))
cellpresentmyo  = dump.read(os.path.join(fileDirx, "TMP", 'cellpresentmyo.dat'))
cellpresentdead = dump.read(os.path.join(fileDirx, "TMP", 'cellpresentdead.dat'))

dt_scale = fipy_interval
sink = boundary_sink * dt_scale

# Boundaries
faces_dirichlet = mesh.facesLeft | mesh.facesRight
faces_wall = mesh.facesTop | mesh.facesBottom

# Re-wrap via `.value` (the raw array)
mmp   = CellVariable(mesh=mesh, value=mmp.value)
pdgf  = CellVariable(mesh=mesh, value=pdgf.value)
ainf  = CellVariable(mesh=mesh, value=ainf.value)
pinf  = CellVariable(mesh=mesh, value=pinf.value)
damps = CellVariable(mesh=mesh, value=damps.value)

cellpresentm1   = CellVariable(mesh=mesh, value=cellpresentm1.value)
cellpresentm2   = CellVariable(mesh=mesh, value=cellpresentm2.value)
cellpresentmyo  = CellVariable(mesh=mesh, value=cellpresentmyo.value)
cellpresentdead = CellVariable(mesh=mesh, value=cellpresentdead.value)

for var in (mmp, pdgf, ainf, pinf, damps):
    var.constrain(0., faces_dirichlet)
    var.faceGrad.constrain(0, faces_wall)

Y_cell = mesh.cellCenters[1]
boundary_mask = CellVariable(mesh=mesh, value=(Y_cell <= min(Y_cell)))

mysolver = LinearGMRESSolver()


eqmmp   = TransientTerm() == DiffusionTerm(coeff=Dmmp*dt_scale)   - ImplicitSourceTerm(Dcmmp*dt_scale)   - ImplicitSourceTerm(sink * boundary_mask) + M1_MMP_secretion*cellpresentm1 + M2_MMP_secretion*cellpresentm2
eqpdgf  = TransientTerm() == DiffusionTerm(coeff=Dpdgf*dt_scale)  - ImplicitSourceTerm(Dcpdgf*dt_scale)  - ImplicitSourceTerm(sink * boundary_mask) + MYO_PDGF_secretion*cellpresentmyo + M2_PDGF_secretion*cellpresentm2
eqainf  = TransientTerm() == DiffusionTerm(coeff=Dainf*dt_scale)  - ImplicitSourceTerm(Dcainf*dt_scale)  - ImplicitSourceTerm(sink * boundary_mask) + M2_AI_secretion*cellpresentm2
eqpinf  = TransientTerm() == DiffusionTerm(coeff=Dpinf*dt_scale)  - ImplicitSourceTerm(Dcpinf*dt_scale)  - ImplicitSourceTerm(sink * boundary_mask) + M1_PI_secretion*cellpresentm1
eqdamps = TransientTerm() == DiffusionTerm(coeff=Ddamps*dt_scale) - ImplicitSourceTerm(Dcdamps*dt_scale) - ImplicitSourceTerm(sink * boundary_mask) + DAMPS_secretion*cellpresentdead

gc.collect()
for i in range(fipy_duration):
    eqmmp.solve(var=mmp, dt=1.0, solver=mysolver)
    eqpdgf.solve(var=pdgf, dt=1.0, solver=mysolver)
    eqainf.solve(var=ainf, dt=1.0, solver=mysolver)
    eqpinf.solve(var=pinf, dt=1.0, solver=mysolver)
    eqdamps.solve(var=damps, dt=1.0, solver=mysolver)

print(rank, len(mesh.cellCenters[0]), len(mmp))

# Write the solved fields back for FiPySteppable to read.
dump.write(mmp,   os.path.join(fileDirx, "TMP", 'signal_mmp.dat'))
dump.write(pdgf,  os.path.join(fileDirx, "TMP", 'signal_pdgf.dat'))
dump.write(ainf,  os.path.join(fileDirx, "TMP", 'signal_ai.dat'))
dump.write(pinf,  os.path.join(fileDirx, "TMP", 'signal_pi.dat'))
dump.write(damps, os.path.join(fileDirx, "TMP", 'signal_damps.dat'))
