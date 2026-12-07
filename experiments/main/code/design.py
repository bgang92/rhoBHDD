"""Section 3 designs. Each (cell, repetition, stream) has an independent fixed seed."""
from dataclasses import dataclass
from pathlib import Path
import os
import numpy as np
from scipy.special import expit

ROOT = Path(__file__).resolve().parents[1]
OUTPUT = Path(os.environ.get("RHOBHDD_OUTPUT", ROOT.parents[1] / "output")) / "main"
N = 5000
B = 1000
REPS = 100
ALPHA = 0.05
BASE_SEED = 260904


@dataclass(frozen=True)
class Cell:
    id: int
    experiment: str
    panel: str
    value: float
    kc: float = 0.0
    kd: float = 0.0
    kf: float = 0.0


def cells():
    settings = []
    for effect, kd, kf in [("Moderate", 1.5, 0.4), ("Strong", 2.5, 0.6)]:
        for density, kc in [("Medium", 2.0), ("High", 1.0)]:
            for kt in range(2, 7):
                settings.append(
                    Cell(len(settings) + 1, "bivariate", f"{effect}, {density}", kt, kc, kd, kf)
                )
    for label, values in [
        ("Signal strength", [2, 2.5, 3, 3.5, 4]),
        ("Block probability", [0.5, 0.6, 0.7, 0.8, 0.9]),
    ]:
        for value in values:
            settings.append(Cell(len(settings) + 1, "univariate", label, value))
    return settings


def rng(cell, rep, stream):
    return np.random.Generator(
        np.random.PCG64(np.random.SeedSequence([BASE_SEED, cell, rep, stream]))
    )


def generate(cell, rep):
    random = rng(cell.id, rep, 0)
    if cell.experiment == "bivariate":
        s_pi, s_f = random.standard_normal((2, N))
        pi = expit(-cell.kc - cell.kd * s_pi)
        mu = 2 * cell.value * expit(cell.kf * s_f)
    else:
        s_pi = s_f = np.arange(1, N + 1, dtype=float)
        strength = cell.panel == "Signal strength"
        probs = [0.9, 0.9, 0.6, 0.6] if strength else [cell.value] * 4
        pi = np.full(N, 0.01)
        for first, prob in zip([1001, 2001, 3001, 4001], probs):
            pi[first - 1 : first + 199] = prob
        mu = np.full(N, cell.value if strength else 3.0)
    truth = random.random(N) < pi
    x = random.standard_normal(N) + truth * mu
    split = rng(cell.id, rep, 1).permutation(N) % 2
    return x, truth, pi, mu, s_pi, s_f, split
