"""CC3D entry point: registers the burn-wound steppables in dependency order (frequencies get
reset during runs, see burn_woundSteppables.py's AnnealingSteppable)."""

from cc3d import CompuCellSetup

from burn_woundSteppables import AnnealingSteppable
CompuCellSetup.register_steppable(steppable=AnnealingSteppable(frequency=1))

from burn_woundSteppables import MechanismsSteppable
CompuCellSetup.register_steppable(steppable=MechanismsSteppable(frequency=1))

from burn_woundSteppables import FiPySteppable
CompuCellSetup.register_steppable(steppable=FiPySteppable(frequency=1)) 

from burn_woundSteppables import PlotSteppable
CompuCellSetup.register_steppable(steppable=PlotSteppable(frequency=1))

from burn_woundSteppables import LatticeSnapshotSteppable
CompuCellSetup.register_steppable(steppable=LatticeSnapshotSteppable(frequency=1))

from burn_woundSteppables import ECMSteppable
CompuCellSetup.register_steppable(steppable=ECMSteppable(frequency=1))

from burn_woundSteppables import ClearSteppable
CompuCellSetup.register_steppable(steppable=ClearSteppable(frequency=1))

from burn_woundSteppables import WoundSteppable
CompuCellSetup.register_steppable(steppable=WoundSteppable(frequency=1))

from burn_woundSteppables import RecruitmentSteppable
CompuCellSetup.register_steppable(steppable=RecruitmentSteppable(frequency=1)) 

from burn_woundSteppables import GhostCleanupSteppable
CompuCellSetup.register_steppable(steppable=GhostCleanupSteppable(frequency=1))

from burn_woundSteppables import MitosisSteppable
CompuCellSetup.register_steppable(steppable=MitosisSteppable(frequency=1))

from burn_woundSteppables import SecretionSteppable
CompuCellSetup.register_steppable(steppable=SecretionSteppable(frequency=1))

CompuCellSetup.run()