"""Pins the readings printed by ``examples/wave_probe.py`` to exact values."""

from __future__ import annotations

import runpy
from fractions import Fraction
from pathlib import Path

from hyperprobability import INFINITY, OMEGA, ONE

EXAMPLE = Path(__file__).resolve().parent.parent / "examples" / "wave_probe.py"
UNIT = Fraction(1)
HALF = Fraction(1, 2)

probe = runpy.run_path(str(EXAMPLE), run_name="wave_probe")


def case(prefix: str):
    return next(c for c in probe["universes"]() if c.name.startswith(prefix))


def measure(prefix: str) -> dict:
    return probe["measure"](case(prefix))


def test_stage_grid_has_fourteen_stages():
    assert len(probe["STAGES"]) == 14


def test_total_variation_is_half_the_l1_distance():
    tv = probe["total_variation"]
    assert tv({"a": UNIT}, {"a": HALF, "b": HALF}, ["a", "b"]) == HALF
    assert tv({"a": UNIT}, {"a": UNIT}, ["a", "b"]) == 0


def test_clock_oscillates_on_successors_and_averages_at_limits():
    m = measure("clock")
    assert m["in_uni"] == {"tick": HALF, "tock": HALF}
    successors, limits = m["stages"][:6], m["stages"][6:]
    assert [law for _, law, _ in successors] == [
        {"tick": UNIT},
        {"tock": UNIT},
        {"tick": UNIT},
        {"tock": UNIT},
        {"tick": UNIT},
        {"tock": UNIT},
    ]
    assert all(distance == HALF for _, _, distance in successors)
    assert all(law == {"tick": HALF, "tock": HALF} for _, law, _ in limits)
    assert all(distance == 0 for _, _, distance in limits)
    assert m["peak"] == HALF
    assert m["strange_loops"] == 0
    assert m["H"] == ONE
    assert m["never"] == 0


def test_loop_guarantee_is_omega_and_escapes_at_the_first_limit():
    m = measure("loop")
    assert m["strange_loops"] == 1
    assert m["in_uni"] == {"a": HALF, "b": HALF}
    assert m["stages"][6][1] == {"out": UNIT}  # stage ω
    assert m["peak"] == UNIT
    assert m["H"] == OMEGA
    assert m["never"] == 0


def test_swap_limits_alternate_then_leave_at_omega_squared():
    m = measure("swap")
    assert m["strange_loops"] == 3
    assert (1, ["a", "b"], 2, "periodic_cycle", True) in m["attractors"]
    assert m["in_uni"] == {"a": UNIT}
    laws = [law for _, law, _ in m["stages"]]
    assert laws[6] == {"b": UNIT}  # stage ω
    assert laws[9] == {"a": UNIT}  # stage ω·2
    assert laws[11] == {"out": UNIT}  # stage ω²
    assert m["H"] == OMEGA**2
    assert m["never"] == 0


def test_coin_has_no_oscillation_to_measure():
    m = measure("coin")
    assert m["in_uni"] == {"H": HALF, "T": HALF}
    assert m["peak"] == 0
    assert m["strange_loops"] == 0
    assert m["H"] == OMEGA
    assert m["never"] == 0


def test_fork_guarantee_waits_for_the_longer_branch():
    m = measure("fork")
    laws = [law for _, law, _ in m["stages"]]
    assert laws[6] == {"x": HALF, "y1": HALF}  # stage ω
    assert laws[7] == {"out": HALF, "y2": HALF}  # stage ω + 1
    assert laws[8] == {"out": UNIT}  # stage ω + 2
    assert m["H"] == OMEGA + 2
    assert m["never"] == 0


def test_dead_end_never_reaches_the_event():
    m = measure("dead end")
    assert m["peak"] == 0
    assert m["H"] is INFINITY
    assert m["never"] == 1


def test_main_reports_every_universe(capsys):
    probe["main"]()
    output = capsys.readouterr().out
    assert output.count("=" * 68) == 6
    assert "H(event) = ω^2" in output
    assert "H(event) = ω + 2" in output
    assert "H(event) = ∞" in output
