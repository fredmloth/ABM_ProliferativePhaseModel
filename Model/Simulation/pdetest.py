"""In-process FiPy reaction-diffusion solver for the burn-wound model's signal fields."""

from fipy import CellVariable, Grid2D, Viewer, TransientTerm, DiffusionTerm, LinearGMRESSolver, ImplicitSourceTerm
from Parameters import *

def tester(cellpresentm1, cellpresentm2, cellpresentmyo, cellpresentdead, signals, mesh):
    '''
    Solves the reaction-diffusion equations for all FiPy-owned fields
    (MMP, PDGF, AI, PI, DAMPS) on `mesh`. Presence arrays carry the per-voxel,
    macro-scale-weighted secreting-cell footprint for each source cell type;
    the per-real-cell secretion coefficients (Parameters.py) are applied here.
    Source→cell mapping mirrors SecretionSteppable before the FiPy migration:
      MMP   ← M1, M2        PDGF ← Myofibroblast, M2
      AI    ← M2            PI   ← M1            DAMPS ← DeadCells
    '''
    
    dt_scale = fipy_interval
    sink = boundary_sink * dt_scale

   
    faces_dirichlet = mesh.facesLeft | mesh.facesRight
    faces_wall = mesh.facesTop | mesh.facesBottom

    # Define the Variables being solved
    mmp = signals[0]
    pdgf = signals[1]
    ainf = signals[2]
    pinf = signals[3]
    damps = signals[4]


    mmp = CellVariable(mesh = mesh,value= mmp)
    pdgf = CellVariable(mesh = mesh,value= pdgf)
    ainf = CellVariable(mesh = mesh,value= ainf)
    pinf = CellVariable(mesh = mesh,value= pinf)
    damps = CellVariable(mesh = mesh,value= damps)

    # Constrain the variables: Dirichlet=0 on the lateral sides, zero-flux on top/bottom faces.
    for var in (mmp, pdgf, ainf, pinf, damps):
        var.constrain(0., faces_dirichlet)
        var.faceGrad.constrain(0, faces_wall)

    Y_cell = mesh.cellCenters[1]
    boundary_mask = CellVariable(mesh=mesh, value=(Y_cell <= min(Y_cell)))

    # Define the solver used
    mysolver=LinearGMRESSolver()

    # Define the equations
    eqmmp = TransientTerm() == DiffusionTerm(coeff=Dmmp*dt_scale) - ImplicitSourceTerm(Dcmmp*dt_scale) - ImplicitSourceTerm(sink * boundary_mask) + M1_MMP_secretion*cellpresentm1 + M2_MMP_secretion*cellpresentm2
    eqpdgf = TransientTerm() == DiffusionTerm(coeff=Dpdgf*dt_scale) - ImplicitSourceTerm(Dcpdgf*dt_scale) - ImplicitSourceTerm(sink * boundary_mask) + MYO_PDGF_secretion*cellpresentmyo + M2_PDGF_secretion*cellpresentm2
    eqainf = TransientTerm() == DiffusionTerm(coeff=Dainf*dt_scale) - ImplicitSourceTerm(Dcainf*dt_scale) - ImplicitSourceTerm(sink * boundary_mask) + M2_AI_secretion*cellpresentm2
    eqpinf = TransientTerm() == DiffusionTerm(coeff=Dpinf*dt_scale) - ImplicitSourceTerm(Dcpinf*dt_scale) - ImplicitSourceTerm(sink * boundary_mask) + M1_PI_secretion*cellpresentm1
    eqdamps = TransientTerm() == DiffusionTerm(coeff=Ddamps*dt_scale) - ImplicitSourceTerm(Dcdamps*dt_scale) - ImplicitSourceTerm(sink * boundary_mask) + DAMPS_secretion*cellpresentdead

    # Solve for the duration(dt)
    for i in range(fipy_duration):
        eqmmp.solve(var= mmp, dt=1.0,solver=mysolver)
        eqpdgf.solve(var= pdgf, dt=1.0,solver=mysolver)
        eqainf.solve(var= ainf, dt=1.0,solver=mysolver)
        eqpinf.solve(var= pinf, dt=1.0,solver=mysolver)
        eqdamps.solve(var= damps, dt=1.0,solver=mysolver)

    return (mmp, pdgf, ainf, pinf, damps)



