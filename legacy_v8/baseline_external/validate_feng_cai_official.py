"""Reduced validation of the unmodified Feng--Cai 2026 core implementation."""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parent
SOURCE = ROOT / "source" / "paper-brm-modified-em-main"
sys.path.insert(0, str(SOURCE))
from v7_MODIFIED_EM import MODIFIED_EM  # noqa: E402


rng = np.random.default_rng(20262026)
n = 2000
items = 6
a_true = np.linspace(0.7, 1.4, items)
b_true = np.linspace(-1.2, 1.2, items)
c_true = -a_true * b_true
theta = rng.normal(size=n)
probability = 1 / (1 + np.exp(-(np.outer(theta, a_true) + c_true)))
response = rng.binomial(1, probability).astype(np.float64)
patterns, frequencies = np.unique(response, axis=0, return_counts=True)

start = time.perf_counter()
standard = MODIFIED_EM().run(
    patterns,
    frequencies,
    s1_iter=300,
    s2_iter=0,
    tol=1e-6,
    get_se=False,
    verbose=False,
)
standard_wall = time.perf_counter() - start

start = time.perf_counter()
modified = MODIFIED_EM().run(
    patterns,
    frequencies,
    s1_iter=300,
    s2_iter=300,
    subset_size=400,
    delta_thr=0.90,
    step=0.5,
    wait=30,
    window_chk=10,
    tol=1e-6,
    get_se=False,
    verbose=False,
)
modified_wall = time.perf_counter() - start

for label, result in (("standard", standard), ("modified", modified)):
    if not np.all(np.isfinite(result["a"])) or not np.all(np.isfinite(result["c"])):
        raise RuntimeError(f"{label} returned non-finite parameters")

summary = {
    "source_sha256": "5456CB0128E7E3BC6056219A8F6D8525A9AC1196EC884BC2E9BC2F24A6DAC419",
    "debug_n": n,
    "debug_items": items,
    "patterns": int(patterns.shape[0]),
    "standard_converged": bool(standard["converged"]),
    "modified_converged": bool(modified["converged"]),
    "standard_wall_seconds": standard_wall,
    "modified_wall_seconds": modified_wall,
    "standard_difficulty_mse_true": float(np.mean((-standard["c"] / standard["a"] - b_true) ** 2)),
    "modified_difficulty_mse_true": float(np.mean((-modified["c"] / modified["a"] - b_true) ** 2)),
    "modified_difficulty_mse_standard": float(
        np.mean((-modified["c"] / modified["a"] + standard["c"] / standard["a"]) ** 2)
    ),
    "standard_s1_updates": int(standard["s1_end"] + 1),
    "modified_s1_updates": int(modified["s1_end"] + 1),
    "modified_s2_updates": int(modified["s2_end"] + 1),
}

output_dir = ROOT / "output"
output_dir.mkdir(parents=True, exist_ok=True)
(output_dir / "official_smoke.json").write_text(
    json.dumps(summary, indent=2), encoding="utf-8"
)
print(json.dumps(summary, indent=2))
