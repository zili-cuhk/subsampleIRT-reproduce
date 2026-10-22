"""Checkpointed repeated benchmark using the unmodified Feng--Cai core.

One checkpoint contains standard EM and modified EM at 20% and 50% for one
dataset. The official source is imported without modification. Raw seconds are
machine-specific; valid comparisons use within-implementation speed ratios and
approximation error relative to that implementation's own full EM solution.
"""

from __future__ import annotations

import csv
import hashlib
import json
import os
import sys
import time
import traceback
from pathlib import Path

import numpy as np


BENCHMARK_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = BENCHMARK_DIR
SOURCE = PROJECT_ROOT / "source" / "paper-brm-modified-em-main"
sys.path.insert(0, str(SOURCE))
from v7_MODIFIED_EM import MODIFIED_EM  # noqa: E402

INPUT_DIR = BENCHMARK_DIR / "input"
# Distinct directory so the earlier results in output/ (run with
# s1_iter=s2_iter=500 for modified EM in every cell) are not overwritten.
OUTPUT_DIR = BENCHMARK_DIR / "output_authors_settings"
CHECKPOINT_DIR = OUTPUT_DIR / "checkpoints"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
CHECKPOINT_DIR.mkdir(parents=True, exist_ok=True)

OFFICIAL_ZIP_SHA256 = "5456CB0128E7E3BC6056219A8F6D8525A9AC1196EC884BC2E9BC2F24A6DAC419"
MAX_NEW_DATASETS = int(os.environ.get("CSDA_MAX_NEW_DATASETS", "1"))
if MAX_NEW_DATASETS < 1:
    raise ValueError("CSDA_MAX_NEW_DATASETS must be positive")


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest().upper()


# Iteration limits follow the authors' published runs in
# baseline_external/source/paper-brm-modified-em-main/:
# - Standard EM (all designs): s1_iter=500, s2_iter=0
#   (v7_RUN_SIMULATION_1.py lines 240-241; v7_RUN_SIMULATION_2.py lines
#   251-252; v7_RUN_SIMULATION_3.py lines 131-132).
# - Modified EM, complete-data 2PL (SIM_2PL; Simulations 1-2):
#   s1_iter=100, s2_iter=100 (v7_RUN_SIMULATION_1.py lines 257-258;
#   v7_RUN_SIMULATION_2.py lines 268-269).
# - Modified EM, missing-by-design forms (SIM_2PL_FORM; Simulation 3):
#   s1_iter=500, s2_iter=500 (v7_RUN_SIMULATION_3.py lines 149-150).
# delta_thr=0.90, step=0.5, wait=30, window_chk=10, tol=1e-6 match the
# authors' grids (e.g. v7_RUN_SIMULATION_2.py lines 40-43 and 47).
MODIFIED_EM_ITERATIONS = {
    "complete": (100, 100),
    "four_forms": (500, 500),
}


def run_em(
    response: np.ndarray, subset_fraction: float | None, design: str
) -> tuple[dict, float]:
    frequencies = np.ones(response.shape[0], dtype=int)
    model = MODIFIED_EM()
    start = time.perf_counter()
    if subset_fraction is None:
        result = model.run(
            response, frequencies, s1_iter=500, s2_iter=0,
            tol=1e-6, get_se=False, verbose=False,
        )
    else:
        s1_iter, s2_iter = MODIFIED_EM_ITERATIONS[design]
        result = model.run(
            response, frequencies, s1_iter=s1_iter, s2_iter=s2_iter,
            subset_size=int(np.floor(response.shape[0] * subset_fraction)),
            delta_thr=0.90, step=0.5, wait=30, window_chk=10,
            tol=1e-6, get_se=False, verbose=False,
        )
    return result, time.perf_counter() - start


def result_is_finite(result: dict) -> bool:
    return bool(
        np.all(np.isfinite(result.get("a", np.array([np.nan]))))
        and np.all(np.isfinite(result.get("c", np.array([np.nan]))))
    )


def row_from_result(
    meta: dict[str, str],
    method: str,
    subset_fraction: float,
    result: dict,
    wall_seconds: float,
    a_true: np.ndarray,
    b_true: np.ndarray,
    standard_a: np.ndarray | None,
    standard_b: np.ndarray | None,
) -> dict:
    finite = result_is_finite(result)
    converged = bool(result.get("converged", False))
    valid = finite and converged
    a = np.asarray(result["a"], dtype=float) if finite else np.full_like(a_true, np.nan)
    c = np.asarray(result["c"], dtype=float) if finite else np.full_like(a_true, np.nan)
    b = -c / a if finite and np.all(a != 0) else np.full_like(b_true, np.nan)
    return {
        **meta,
        "method": method,
        "subset_fraction": subset_fraction,
        "converged": converged,
        "finite": finite,
        "valid": valid,
        "wall_seconds": wall_seconds,
        "reported_seconds": float(result.get("s1_time", np.nan) + result.get("s2_time", np.nan)),
        "s1_updates": int(result.get("s1_end", -1) + 1),
        "s2_updates": 0 if method == "feng_cai_standard_em" else int(result.get("s2_end", -1) + 1),
        "min_discrimination": float(np.min(a)) if finite else np.nan,
        "max_discrimination": float(np.max(a)) if finite else np.nan,
        "difficulty_mse_true": float(np.mean((b - b_true) ** 2)) if finite else np.nan,
        "discrimination_mse_true": float(np.mean((a - a_true) ** 2)) if finite else np.nan,
        "difficulty_mse_own_full": (
            0.0 if method == "feng_cai_standard_em"
            else float(np.mean((b - standard_b) ** 2)) if finite and standard_b is not None
            else np.nan
        ),
        "discrimination_mse_own_full": (
            0.0 if method == "feng_cai_standard_em"
            else float(np.mean((a - standard_a) ** 2)) if finite and standard_a is not None
            else np.nan
        ),
    }


def checkpoint_path(cell: str, dataset_rep: int) -> Path:
    return CHECKPOINT_DIR / f"{cell}_dataset_{dataset_rep:03d}.json"


def rebuild_combined() -> list[dict]:
    rows: list[dict] = []
    for path in sorted(CHECKPOINT_DIR.glob("*.json")):
        payload = json.loads(path.read_text(encoding="utf-8"))
        rows.extend(payload["rows"])
    if rows:
        fieldnames = list(rows[0])
        with (OUTPUT_DIR / "feng_cai_repeated_results.csv").open(
            "w", newline="", encoding="utf-8"
        ) as stream:
            writer = csv.DictWriter(stream, fieldnames=fieldnames)
            writer.writeheader()
            writer.writerows(rows)
        (OUTPUT_DIR / "feng_cai_repeated_results.json").write_text(
            json.dumps(rows, indent=2, allow_nan=True), encoding="utf-8"
        )
    return rows


# Warm Numba before any formal timing.
rng = np.random.default_rng(101)
warmup = rng.binomial(1, 0.5, size=(100, 2)).astype(float)
MODIFIED_EM().run(
    warmup, np.ones(warmup.shape[0], dtype=int),
    s1_iter=2, s2_iter=0, get_se=False, verbose=False,
)

with (INPUT_DIR / "manifest.csv").open(newline="", encoding="utf-8-sig") as stream:
    manifest = list(csv.DictReader(stream))

new_datasets = 0
CELLS = [c for c in os.environ.get("CSDA_CELLS", "").split(",") if c]
for entry in manifest:
    cell = entry["cell"]
    if CELLS and cell not in CELLS:
        continue
    dataset_rep = int(entry["dataset_rep"])
    target = checkpoint_path(cell, dataset_rep)
    if target.exists():
        continue
    if new_datasets >= MAX_NEW_DATASETS:
        break

    response_path = INPUT_DIR / entry["response_file"]
    truth_path = INPUT_DIR / entry["truth_file"]
    meta = {
        "cell": cell,
        "dataset_rep": dataset_rep,
        "data_seed": int(entry["data_seed"]),
        "n": int(entry["n"]),
        "items": int(entry["items"]),
        "design": entry["design"],
        "response_sha256": sha256(response_path),
        "truth_sha256": sha256(truth_path),
        "official_source_zip_sha256": OFFICIAL_ZIP_SHA256,
    }
    rows: list[dict] = []
    error = ""
    started = time.strftime("%Y-%m-%dT%H:%M:%S%z")
    try:
        response = np.loadtxt(response_path, delimiter=",")
        truth = np.loadtxt(truth_path, delimiter=",", skiprows=1)
        a_true = truth[:, 1]
        b_true = truth[:, 2]

        standard, standard_wall = run_em(response, None, meta["design"])
        standard_a = np.asarray(standard["a"], dtype=float) if result_is_finite(standard) else None
        standard_b = (
            -np.asarray(standard["c"], dtype=float) / standard_a
            if standard_a is not None and np.all(standard_a != 0) else None
        )
        rows.append(row_from_result(
            meta, "feng_cai_standard_em", 1.0, standard, standard_wall,
            a_true, b_true, standard_a, standard_b,
        ))

        for fraction in (0.20, 0.50):
            modified, modified_wall = run_em(response, fraction, meta["design"])
            rows.append(row_from_result(
                meta, "feng_cai_modified_em", fraction, modified, modified_wall,
                a_true, b_true, standard_a, standard_b,
            ))
    except Exception:
        error = traceback.format_exc()

    payload = {
        "cell": cell,
        "dataset_rep": dataset_rep,
        "started": started,
        "finished": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "complete": len(rows) == 3 and error == "",
        "error": error,
        "rows": rows,
    }
    target.write_text(json.dumps(payload, indent=2, allow_nan=True), encoding="utf-8")
    new_datasets += 1
    print(
        f"completed cell={cell} dataset_rep={dataset_rep} "
        f"rows={len(rows)} error={bool(error)}"
    )

combined = rebuild_combined()
print(f"CSDA_FENG_CAI_CHECKPOINT datasets_new={new_datasets} rows_total={len(combined)}")
