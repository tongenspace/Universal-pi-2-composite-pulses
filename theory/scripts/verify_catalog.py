"""Verify all published sequences (Tables III-V and Appendix A).

Writes theory/results/catalog_checks/:
  cancellation_all.csv   Target error, largest cancelled coefficient, and leading RMS
                         for all 39 entries in theory/data/pulses.json.
  disk_area_all_d.csv    Accepted disk areas for UVH4d-UVH13d (Table V) using 2^20
                         scrambled Sobol points, a second scramble, and a 2^18 check.
  summary.json           Aggregate verification summary.

Run from the repository root:
    python theory/scripts/verify_catalog.py
"""
import json
import sys
from pathlib import Path

THEORY = Path(__file__).resolve().parents[1]
if str(THEORY) not in sys.path:
    sys.path.insert(0, str(THEORY))

from uvh_validation.artifacts import write_csv
from uvh_validation.catalog import CATALOG
from uvh_validation.validation import cancellation_report, disk_area_percent

OUT = THEORY / "results" / "catalog_checks"


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    names = sorted(CATALOG, key=lambda s: (s[-1], int(s[3:-1])))
    rows, _ = cancellation_report(names, tolerance=1e-10)
    write_csv(OUT / "cancellation_all.csv", rows)

    failed = [r["sequence"] for r in rows if not r["passed"]]
    tabulated = [r for r in rows if r["sequence"] != "UVH1s"]
    worst = max(max(r["target_error"], r["max_cancelled_coefficient"]) for r in tabulated)
    print(f"cancellation: {len(tabulated)} tabulated sequences, largest residual {worst:.2e}, "
          f"failed: {failed or 'none'}")

    d_names = [n for n in names if n.endswith("d")]
    fine = disk_area_percent(d_names, sample_power=20, seed=20260924)
    repeat = disk_area_percent(d_names, sample_power=20, seed=20260925)
    coarse = disk_area_percent(d_names, sample_power=18, seed=20260924)
    area_rows = []
    for n in d_names:
        values = (coarse[n], fine[n], repeat[n])
        area_rows.append(dict(
            sequence=n,
            coarse_percent=coarse[n],
            fine_percent=fine[n],
            repeat_percent=repeat[n],
            mean_fine_percent=(fine[n] + repeat[n]) / 2,
            empirical_spread_pp=max(values) - min(values),
        ))
    write_csv(OUT / "disk_area_all_d.csv", area_rows)
    for r in area_rows:
        print(f"{r['sequence']:7s} area {r['mean_fine_percent']:6.2f} %  spread {r['empirical_spread_pp']:.4f} pp")

    summary = dict(
        tabulated_sequences=len(tabulated),
        largest_residual=worst,
        failed=failed,
        largest_area_spread_pp=max(r["empirical_spread_pp"] for r in area_rows),
    )
    (OUT / "summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    if failed:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
