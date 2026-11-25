"""Execute the companion notebooks from fresh kernels, preserving their outputs."""
import argparse
import json
from pathlib import Path
import sys
import nbformat
from nbclient import NotebookClient

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from uvh_validation.drag import configuration_issues


def _verify_figure3_outputs():
    config_path = ROOT / "data/figure3_parameters.json"
    config = json.loads(config_path.read_text(encoding="utf-8"))
    issues = configuration_issues(config)
    if issues:
        print("Invalid Figure 3 parameter configuration:\n" + "\n".join(issues), file=sys.stderr)
        return 2
    drag_report = ROOT / "results/figure_3/artifacts/iqm_drag/run.json"
    drag_pdf = ROOT / "results/figure_3/figure_3_iqm_two_vs_five_level_drag.pdf"
    if not drag_report.exists():
        print("Figure 3 run.json was not generated.", file=sys.stderr)
        return 2
    if not drag_pdf.exists():
        print("Figure 3 PDF was not generated.", file=sys.stderr)
        return 2
    report = json.loads(drag_report.read_text(encoding="utf-8"))
    if report["model"]["levels"] != [2, 5]:
        print(f"Expected two- and five-level contours, got {report['model']['levels']}", file=sys.stderr)
        return 2
    omega_ref_MHz = float(config["omega_ref_MHz"])
    for key, lvl in (("two_level", "2"), ("three_level_nominal_diagnostic", "3"), ("five_level", "5")):
        cal = report["calibrations"][lvl]
        if abs(cal["gain"] - config[key]["kappa"]) > 1e-10:
            print(f"Calibration kappa mismatch for {key}", file=sys.stderr)
            return 2
        if abs(cal["offset"] * omega_ref_MHz - config[key]["carrier_offset_MHz"]) > 1e-8:
            print(f"Calibration carrier offset mismatch for {key}", file=sys.stderr)
            return 2
    return 0


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--only", choices=["all", "square", "drag"], default="all")
    parser.add_argument("--kernel", default="python3")
    parser.add_argument("--require-figure3", action="store_true",
                        help="Exit with status 2 unless fixed-parameter Figure 3 simulation completed.")
    args = parser.parse_args()
    selections = {
        "square": "01_figures_1_2_square_pulses.ipynb",
        "drag": "figure_3_iqm_drag.ipynb",
    }
    if args.require_figure3 and args.only == "square":
        parser.error("--require-figure3 requires --only drag or --only all")
    for key, filename in selections.items():
        if args.only not in (key, "all"):
            continue
        path = ROOT / "notebooks" / filename
        notebook = nbformat.read(path, as_version=4)
        nbformat.validate(notebook)
        print(f"Executing {filename}", flush=True)
        client = NotebookClient(notebook, timeout=3600, kernel_name=args.kernel,
                                resources={"metadata": {"path": str(ROOT)}}, allow_errors=False)
        client.execute()
        # Keep the saved notebook portable even when a local kernel alias was used.
        notebook.metadata.kernelspec = dict(display_name="Python 3", language="python", name="python3")
        nbformat.validate(notebook)
        nbformat.write(notebook, path)
    square_report = ROOT / "results/figures_1_2/validation_report.json"
    if square_report.exists():
        status = json.loads(square_report.read_text(encoding="utf-8"))["status"]
        print(f"figures_1_2: {status}", flush=True)
    drag_report = ROOT / "results/figure_3/artifacts/iqm_drag/run.json"
    if drag_report.exists():
        report = json.loads(drag_report.read_text(encoding="utf-8"))
        print(f"figure_3: {len(report['sequence_names'])} sequences; "
              f"models {report['model']['levels']}; nominal and grid checks recorded", flush=True)
    if args.require_figure3:
        return _verify_figure3_outputs()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
