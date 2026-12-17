"""Step 2: scenarios (which arms change) and dosages (how strongly).

Healthy-type events come from single-cell DNA studies of normal breast
(Lin et al. 2024; Williams et al. 2024): 1q gain and 3p, 7q, 10q, 16q and 22q loss.
For each number of arms (1-4) several different combinations are drawn, so the
result is not tied to one fixed order of events.

Controls
  control  : an exact copy with no change (false calls by chance)
  cancer3  : 1q, 8q and 16p gain (8q and 16p gains are common in cancer, rare in normal)
  cancer7  : 1q, 8q, 16p, 17q, 20q gain + 16q, 17p loss (high burden)
"""
from __future__ import annotations

import itertools
from dataclasses import dataclass, field

import numpy as np

HEALTHY_EVENTS: list[tuple[str, str]] = [
    ("1q", "gain"), ("3p", "loss"), ("7q", "loss"),
    ("10q", "loss"), ("16q", "loss"), ("22q", "loss"),
]

CANCER_SCENARIOS: dict[str, list[tuple[str, str]]] = {
    "cancer3": [("1q", "gain"), ("8q", "gain"), ("16p", "gain")],
    "cancer7": [("1q", "gain"), ("8q", "gain"), ("16p", "gain"), ("17q", "gain"),
                ("20q", "gain"), ("16q", "loss"), ("17p", "loss")],
}

DEFAULT_DOSAGES = (0.25, 0.5, 0.75, 1.0)


@dataclass(frozen=True)
class Scenario:
    scenario_id: str
    kind: str                      # "healthy", "control" or "cancer"
    events: tuple = field(default_factory=tuple)  # ((arm, "gain"/"loss"), ...)

    @property
    def n_arms(self) -> int:
        return len(self.events)

    @property
    def label(self) -> str:
        if not self.events:
            return "no change"
        return ", ".join(f"{a}{'+' if d == 'gain' else '-'}" for a, d in self.events)


def build_scenarios(n_combos: int = 3, max_arms: int = 4, all_combos: bool = False,
                    seed: int = 0) -> list[Scenario]:
    """Healthy-type scenarios for 1..max_arms arms, plus controls.

    With all_combos=False, n_combos combinations are drawn at random per arm
    count (all of them if fewer exist); with all_combos=True every
    combination is used (6 + 15 + 20 + 15 = 56 for 1-4 arms).
    """
    rng = np.random.default_rng(seed)
    out = [Scenario("control", "control", ())]
    for k in range(1, max_arms + 1):
        combos = list(itertools.combinations(HEALTHY_EVENTS, k))
        if not all_combos and len(combos) > n_combos:
            idx = rng.choice(len(combos), size=n_combos, replace=False)
            combos = [combos[i] for i in sorted(idx)]
        for j, c in enumerate(combos):
            out.append(Scenario(f"healthy{k}_{j + 1}", "healthy", tuple(c)))
    for sid, ev in CANCER_SCENARIOS.items():
        out.append(Scenario(sid, "cancer", tuple(ev)))
    return out


def build_conditions(scenarios: list[Scenario], dosages=DEFAULT_DOSAGES) -> list[tuple[Scenario, float]]:
    """Every (scenario, dosage) pair. The control is repeated at each dosage so
    every dosage has its own chance-level baseline (the copy itself is unchanged)."""
    return [(s, float(d)) for s in scenarios for d in dosages]
