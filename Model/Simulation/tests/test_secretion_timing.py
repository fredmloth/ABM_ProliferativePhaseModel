"""Timing invariant tests for SecretionSteppable gates.

CC3D steppable internals cannot be unit-tested without the CC3D runtime.
These tests verify the Parameters.py timing constants that drive both gates
so that any regression (e.g. accidentally re-merging the gates) is caught.

Run with:
    cd Model/Simulation
    python3 -m pytest tests/test_secretion_timing.py -v
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent))

import Parameters as param

ANNEALING_END      = param.establishment_mcs + param.annealing_mcs
BIOLOGY_START      = ANNEALING_END + param.field_settle_mcs
SECRETION_INTERVAL = 50  # hardcoded in SecretionSteppable.step()


def test_wound_zone_applied_before_annealing_ends():
    """Dead cells (wound zone) exist from establishment_mcs onward.
    This must be before annealing ends so dead cells are present when
    DAMPS secretion opens."""
    assert param.establishment_mcs < ANNEALING_END, (
        f"Wound zone MCS ({param.establishment_mcs}) must be < "
        f"annealing end ({ANNEALING_END})"
    )


def test_annealing_end_before_biology_gate():
    """DAMPS secretion (new gate: not is_annealing) fires at annealing end.
    This must be strictly before the biology gate so M1 cells have time
    to navigate before the first phagocytosis check."""
    assert ANNEALING_END < BIOLOGY_START, (
        f"Annealing end ({ANNEALING_END}) must be < biology gate ({BIOLOGY_START})"
    )


def test_field_settle_provides_at_least_one_secretion_interval():
    """M1 cells need at least one DAMPS secretion event (every 50 MCS) before
    the first phagocytosis check. field_settle_mcs must be >= secretion interval."""
    assert param.field_settle_mcs >= SECRETION_INTERVAL, (
        f"field_settle_mcs ({param.field_settle_mcs}) must be >= "
        f"secretion interval ({SECRETION_INTERVAL}) so at least one DAMPS "
        f"secretion fires before phagocytosis gate opens"
    )


def test_damps_first_fire_is_before_biology_start():
    """First DAMPS secretion fire after annealing end must be < biology gate.
    gate: not is_annealing and mcs % 50 == 0
    First fire = next multiple of 50 at or after ANNEALING_END."""
    remainder = ANNEALING_END % SECRETION_INTERVAL
    first_fire = ANNEALING_END if remainder == 0 else ANNEALING_END + (SECRETION_INTERVAL - remainder)
    assert first_fire < BIOLOGY_START, (
        f"First DAMPS fire at MCS {first_fire} must be < biology gate {BIOLOGY_START}. "
        f"Increase field_settle_mcs (currently {param.field_settle_mcs}) if this fails."
    )
