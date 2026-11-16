"""Wave probe: the spectral reading of six small universes.

For each universe this prints the attractors at every limit level with their
period and kind, the number of strange loops, the in-universe law (the
zero-frequency component), the law at sampled stages with its distance from
that component, the guarantee stage ``H`` of the event, and ``P(never)``.

The probe reads the universes and does not change them. The in-universe law
is a convex mixture of attractor laws, so it carries no phase. On successor
stages the law of a periodic attractor oscillates about it; at limit stages
the law is the collapse of the limit rule, which can leave the oscillation
entirely. The tests in ``tests/test_wave_probe.py`` pin each reading.

Run it with ``python examples/wave_probe.py``.
"""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction

from hyperprobability import (
    OMEGA,
    TransfiniteLaw,
    Universe,
    hyperprobability,
    strange_loops,
)

HALF = Fraction(1, 2)
ZERO = Fraction(0)
ONE = Fraction(1)

STAGES = [
    0,
    1,
    2,
    3,
    4,
    5,
    OMEGA,
    OMEGA + 1,
    OMEGA + 2,
    OMEGA * 2,
    OMEGA * 2 + 1,
    OMEGA**2,
    OMEGA**2 + 1,
    OMEGA**3,
]


@dataclass(frozen=True)
class Case:
    """A probe universe, its states, its initial law, and the event probed."""

    name: str
    universe: Universe
    states: list
    mu: dict
    event: str


def universes() -> list[Case]:
    """The six probe universes, in the order the probe reports them."""
    pair = frozenset({"a", "b"})
    return [
        Case(
            "clock (pure 2-cycle, no limits)",
            Universe.deterministic({"tick": "tock", "tock": "tick"}),
            ["tick", "tock"],
            {"tick": ONE},
            "tock",
        ),
        Case(
            "loop (2-cycle whose limit escapes)",
            Universe.deterministic({"a": "b", "b": "a", "out": "out"}, [{pair: "out"}]),
            ["a", "b", "out"],
            {"a": ONE},
            "out",
        ),
        Case(
            "swap (two fixed points that swap at every limit)",
            Universe.deterministic(
                {"a": "a", "b": "b", "out": "out"},
                [
                    {frozenset({"a"}): "b", frozenset({"b"}): "a"},
                    {pair: "out"},
                ],
            ),
            ["a", "b", "out"],
            {"a": ONE},
            "out",
        ),
        Case(
            "coin (every state -> fair toss)",
            Universe({"H": {"H": HALF, "T": HALF}, "T": {"H": HALF, "T": HALF}}),
            ["H", "T"],
            {"H": HALF, "T": HALF},
            "H",
        ),
        Case(
            "fork (loop whose limit splits two ways out)",
            Universe.deterministic(
                {
                    "a": "b",
                    "b": "a",
                    "x": "out",
                    "y1": "y2",
                    "y2": "out",
                    "out": "out",
                },
                [{pair: {"x": HALF, "y1": HALF}}],
            ),
            ["a", "b", "x", "y1", "y2", "out"],
            {"a": ONE},
            "out",
        ),
        Case(
            "dead end (never reaches the event)",
            Universe.deterministic({"a": "a", "out": "out"}),
            ["a", "out"],
            {"a": ONE},
            "out",
        ),
    ]


def total_variation(p: dict, q: dict, states: list) -> Fraction:
    """Half the L1 distance between two laws over ``states``."""
    return sum((abs(p.get(s, ZERO) - q.get(s, ZERO)) for s in states), ZERO) / 2


def measure(case: Case) -> dict:
    """The probe's numbers for one universe, as exact values where possible."""
    universe, states, mu = case.universe, case.states, case.mu
    dc = universe.in_uni(mu)
    stages = []
    for stage in STAGES:
        law = universe.law(mu, stage)
        stages.append((stage, law, total_variation(law, dc, states)))
    attractors = [
        (level, sorted(at.states), at.period, at.kind, not at.collapses)
        for level in range(universe.depth + 1)
        for at in universe.attractors(level)
    ]
    return {
        "attractors": attractors,
        "strange_loops": len(strange_loops(universe)),
        "in_uni": dc,
        "stages": stages,
        "peak": max(distance for _, _, distance in stages),
        "H": hyperprobability(universe, case.event, mu),
        "never": TransfiniteLaw(universe, case.event, mu).never(),
    }


def report(case: Case) -> None:
    """Print the probe's numbers for one universe."""
    m = measure(case)
    print("=" * 68)
    print(f"{case.name}: states={case.states} event={case.event}")
    for level, members, period, kind, strange in m["attractors"]:
        print(
            f"  level {level}: attractor {members} "
            f"period={period} kind={kind} strange_loop={strange}"
        )
    print(f"  strange loops total: {m['strange_loops']}")
    print(f"  in_uni (DC / zero-frequency): {dict(sorted(m['in_uni'].items()))}")
    for stage, law, distance in m["stages"]:
        print(
            f"  stage {str(stage):>10}: {dict(sorted(law.items()))}  |d-dc|={float(distance):.4f}"
        )
    print(f"  peak deviation from DC across sampled stages: {float(m['peak']):.4f}")
    print(f"  H(event) = {m['H']}")
    print(f"  P(never) = {m['never']}")


def main() -> None:
    for case in universes():
        report(case)


if __name__ == "__main__":
    main()
