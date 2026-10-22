"""Run the unmodified Feng--Cai core on two frozen comparison datasets."""

from __future__ import annotations

import csv
import json
import sys
import time
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parent
SOURCE = ROOT / "source" / "paper-brm-modified-em-main"
sys.path.insert(0, str(SOURCE))
from v7_MODIFIED_EM import MODIFIED_EM  # noqa: E402


def run_em(response: np.ndarray, subset_fraction: float | None) -> tuple[dict, float]:
    frequencies = np.ones(response.shape[0], dtype=int)
    model = MODIFIED_EM()
    start = time.perf_counter()
    if subset_fraction is None:
        result = model.run(
            response,
            frequencies,
            s1_iter=500,
            s2_iter=0,
            tol=1e-6,
            get_se=False,
            verbose=False,
        )
    else:
        result = model.run(
            response,
            frequencies,
            s1_iter=500,
            s2_iter=500,
            subset_size=int(np.floor(response.shape[0] * subset_fraction)),
            delta_thr=0.90,
            step=0.5,
            wait=30,
            window_chk=10,
            tol=1e-6,
            get_se=False,
            verbose=False,
        )
    return result, time.perf_counter() - start


# Warm up the numba kernels before timing the frozen cells.
rng = np.random.default_rng(101)
warmup = rng.binomial(1, 0.5, size=(100, 2)).astype(float)
MODIFIED_EM().run(
    warmup,
    np.ones(warmup.shape[0], dtype=int),
    s1_iter=2,
    s2_iter=0,
    get_se=False,
    verbose=False,
)

records: list[dict] = []
for cell in ("J20_complete", "J40_four_forms"):
    response = np.loadtxt(ROOT / "input" / f"{cell}_Y.csv", delimiter=",")
    truth = np.loadtxt(
        ROOT / "input" / f"{cell}_truth.csv", delimiter=",", skiprows=1
    )
    a_true = truth[:, 1]
    b_true = truth[:, 2]

    standard, standard_wall = run_em(response, None)
    standard_b = -standard["c"] / standard["a"]
    records.append(
        {
            "cell": cell,
            "method": "feng_cai_standard_em",
            "subset_fraction": 1.0,
            "converged": bool(standard["converged"]),
            "wall_seconds": standard_wall,
            "reported_seconds": float(standard["s1_time"] + standard["s2_time"]),
            "s1_updates": int(standard["s1_end"] + 1),
            "s2_updates": 0,
            "difficulty_mse_true": float(np.mean((standard_b - b_true) ** 2)),
            "discrimination_mse_true": float(np.mean((standard["a"] - a_true) ** 2)),
            "difficulty_mse_standard": 0.0,
            "discrimination_mse_standard": 0.0,
        }
    )

    for subset_fraction in (0.20, 0.50):
        modified, modified_wall = run_em(response, subset_fraction)
        modified_b = -modified["c"] / modified["a"]
        records.append(
            {
                "cell": cell,
                "method": "feng_cai_modified_em",
                "subset_fraction": subset_fraction,
                "converged": bool(modified["converged"]),
                "wall_seconds": modified_wall,
                "reported_seconds": float(modified["s1_time"] + modified["s2_time"]),
                "s1_updates": int(modified["s1_end"] + 1),
                "s2_updates": int(modified["s2_end"] + 1),
                "difficulty_mse_true": float(np.mean((modified_b - b_true) ** 2)),
                "discrimination_mse_true": float(np.mean((modified["a"] - a_true) ** 2)),
                "difficulty_mse_standard": float(np.mean((modified_b - standard_b) ** 2)),
                "discrimination_mse_standard": float(np.mean((modified["a"] - standard["a"]) ** 2)),
            }
        )

output_dir = ROOT / "output"
output_dir.mkdir(parents=True, exist_ok=True)
fieldnames = list(records[0])
with (output_dir / "feng_cai_frozen_comparison.csv").open(
    "w", newline="", encoding="utf-8"
) as stream:
    writer = csv.DictWriter(stream, fieldnames=fieldnames)
    writer.writeheader()
    writer.writerows(records)

(output_dir / "feng_cai_frozen_comparison.json").write_text(
    json.dumps(records, indent=2), encoding="utf-8"
)
print(json.dumps(records, indent=2))
