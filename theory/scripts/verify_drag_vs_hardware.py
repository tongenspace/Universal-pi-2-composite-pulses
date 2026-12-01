"""Verify the nominal five-level DRAG model against IQM Garnet Panel C data.

Compares the unadjusted five-level cosine-DRAG model of Section IV C
(theory/data/figure3_parameters.json and theory/data/pulses.json) against the
archived 20-qubit ensemble detuning sweeps at zero amplitude error (Panel C,
epsilon = 0, Delta/(2*pi) in [-9, 9] MHz) under experiment/data/processed/figure_data/.

No parameters are fitted to the hardware measurements. All frequencies in the
internal ODE solver are angular frequencies in rad/ns (hbar = 1); detuning axes
and slopes in outputs use cyclic frequency Delta/(2*pi) in MHz.

Outputs (written under theory/results/drag_vs_hardware/):
  - drag_vs_hardware_detuning.pdf     Manuscript-style two-panel figure
  - drag_vs_hardware_detuning.png     300 dpi preview image
  - detuning_comparison_summary.json  Verified slopes, RMS residuals, and metadata
  - detuning_comparison_curves.csv    Point-by-point measured vs. model table

Modes:
  (default)   Compute predictions, assert verification tolerances, write all
              tables and figures.
  --verify    Compute predictions and assert tolerances against checked-in
              summary JSON and experimental data without rewriting figures.
"""
from __future__ import annotations

import argparse
import csv
import json
import platform
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import scipy

THEORY_ROOT = Path(__file__).resolve().parents[1]
REPO_ROOT = THEORY_ROOT.parent
if str(THEORY_ROOT) not in sys.path:
    sys.path.insert(0, str(THEORY_ROOT))

from uvh_validation.catalog import phases as catalog_phases
from uvh_validation.drag import (
    DragParameters,
    configuration_issues,
    drag_primitive,
    parameters_from_config,
    populations as drag_populations,
)

CONFIG_PATH = THEORY_ROOT / "data" / "figure3_parameters.json"
FIGURE_DATA_DIR = REPO_ROOT / "experiment" / "data" / "processed" / "figure_data"
OUTPUT_DIR = THEORY_ROOT / "results" / "drag_vs_hardware"

PANEL_C_JOBS = {
    "UVHs": "01a0a597-81f1-7011-9024-b8d544cd9dd8",
    "UVHa": "01a072a4-ca2f-7a62-a49e-a7eeaa1b8e17",
    "UVHd": "01a0a57e-4c4f-7f82-af6d-66730fad5648",
}

# Match the exact color and marker assignments from validation_panels_C_D.pdf
UVHS_STYLE = {
    "standard_pi_2": ("PRX($\\pi/2, 0$)", "#1f77b4", "o"),
    "UVH5s": ("UVH5s", "#ff7f0e", "s"),
    "UVH7s": ("UVH7s", "#2ca02c", "^"),
    "UVH9s": ("UVH9s", "#d62728", "D"),
    "UVH11s": ("UVH11s", "#9467bd", "v"),
    "UVH13s": ("UVH13s", "#8c564b", "P"),
}

FIGURE3_CIRCUITS = ("standard_pi_2", "UVH5s", "UVH9s", "UVH13s")
ALL_UVHS_CIRCUITS = ("standard_pi_2", "UVH5s", "UVH7s", "UVH9s", "UVH11s", "UVH13s")
SLOPE_WINDOW_MHZ = 4.0


def load_config():
    config = json.loads(CONFIG_PATH.read_text(encoding="utf-8"))
    issues = configuration_issues(config)
    if issues:
        raise ValueError("Invalid Figure 3 parameter configuration:\n" + "\n".join(issues))
    return config


def load_panel_c_csv(job_id: str) -> dict[str, dict[str, np.ndarray]]:
    path = FIGURE_DATA_DIR / f"{job_id}.csv"
    grouped: dict[str, list[tuple[int, float, float, float]]] = {}
    with path.open(newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            grouped.setdefault(row["circuit"], []).append((
                int(row["sweep_idx"]),
                float(row["detuning_MHz"]),
                float(row["p1_mean"]),
                float(row["sem_across_qubits"]),
            ))
    result = {}
    for circuit, rows in grouped.items():
        rows.sort(key=lambda item: item[0])
        result[circuit] = {
            "detuning_MHz": np.array([item[1] for item in rows], dtype=float),
            "p1_mean": np.array([item[2] for item in rows], dtype=float),
            "sem": np.array([item[3] for item in rows], dtype=float),
        }
    return result


def linear_slope(detuning_MHz: np.ndarray, p1: np.ndarray,
                 half_window_MHz: float = SLOPE_WINDOW_MHZ) -> float:
    mask = np.abs(detuning_MHz) <= half_window_MHz + 1e-12
    slope, _ = np.polyfit(detuning_MHz[mask], p1[mask], 1)
    return float(slope)


def compute_comparison(config: dict):
    params_5 = parameters_from_config(config, "five_level")
    omega0_MHz = float(params_5.omega0 / (2.0 * np.pi) * 1000.0)
    omega_ref_MHz = float(config["omega_ref_MHz"])

    # Purely real-envelope reference drive (Omega_Q = 0, Appendix B even symmetry)
    params_real = DragParameters(
        levels=2,
        duration_ns=params_5.duration_ns,
        anharmonicity_MHz=params_5.anharmonicity_MHz,
        kappa=1.0,
        carrier_offset_MHz=0.0,
        beta_ns=0.0,
    )

    exp_data = {fam: load_panel_c_csv(jid) for fam, jid in PANEL_C_JOBS.items()}
    det_exp = exp_data["UVHs"]["standard_pi_2"]["detuning_MHz"]
    for fam in PANEL_C_JOBS:
        if not np.allclose(exp_data[fam]["standard_pi_2"]["detuning_MHz"], det_exp, atol=1e-12):
            raise ValueError(f"Detuning grid mismatch in Panel C job for {fam}")

    det_ratio_exp = det_exp / omega0_MHz
    u5_exp = drag_primitive(np.ones_like(det_ratio_exp), det_ratio_exp, params_5,
                            rtol=2e-12, atol=2e-14)
    u_real_exp = drag_primitive(np.ones_like(det_exp), det_exp / omega_ref_MHz, params_real,
                                rtol=2e-12, atol=2e-14)

    # Dense grid for smooth plotted theory curves
    det_dense = np.linspace(float(det_exp[0]), float(det_exp[-1]), 181)
    u5_dense = drag_primitive(np.ones_like(det_dense), det_dense / omega0_MHz, params_5,
                              rtol=2e-12, atol=2e-14)
    u_real_dense = drag_primitive(np.ones_like(det_dense), det_dense / omega_ref_MHz, params_real,
                                  rtol=2e-12, atol=2e-14)

    _, p1_real_exp, _ = drag_populations(u_real_exp, catalog_phases("UVH1s"))
    _, p1_real_dense, _ = drag_populations(u_real_dense, catalog_phases("UVH1s"))

    sequence_metrics = {}
    model_exp = {}
    model_dense = {}
    leakage_exp = {}

    for circuit in ALL_UVHS_CIRCUITS:
        seq_name = "UVH1s" if circuit == "standard_pi_2" else circuit
        ph = catalog_phases(seq_name)
        _, p1_mod, leak_mod = drag_populations(u5_exp, ph)
        _, p1_mod_dense, _ = drag_populations(u5_dense, ph)
        p1_meas = exp_data["UVHs"][circuit]["p1_mean"]
        sem_meas = exp_data["UVHs"][circuit]["sem"]
        diff = p1_meas - p1_mod

        model_exp[circuit] = p1_mod
        model_dense[circuit] = p1_mod_dense
        leakage_exp[circuit] = leak_mod
        sequence_metrics[circuit] = {
            "catalog_name": seq_name,
            "in_figure3": circuit in FIGURE3_CIRCUITS,
            "rms_deviation": float(np.sqrt(np.mean(diff ** 2))),
            "max_abs_deviation": float(np.max(np.abs(diff))),
            "mean_signed_deviation": float(np.mean(diff)),
            "mean_sem": float(np.mean(sem_meas)),
            "max_model_leakage": float(np.max(leak_mod)),
        }

    # Native primitive slope across all three zero-amplitude-error runs
    prx_slopes = {}
    for fam in ("UVHs", "UVHa", "UVHd"):
        y = exp_data[fam]["standard_pi_2"]["p1_mean"]
        prx_slopes[fam] = {
            "job_id": PANEL_C_JOBS[fam],
            "slope_per_MHz": linear_slope(det_exp, y),
            "full_sweep_rms_vs_five_level_drag": float(
                np.sqrt(np.mean((y - model_exp["standard_pi_2"]) ** 2))
            ),
        }

    mean_measured_slope = float(np.mean([v["slope_per_MHz"] for v in prx_slopes.values()]))
    model_drag_slope = linear_slope(det_exp, model_exp["standard_pi_2"])
    model_real_slope = linear_slope(det_exp, p1_real_exp)

    summary = {
        "description": (
            "Zero-fit comparison of the nominal five-level cosine-DRAG model "
            "(Section IV C) against IQM Garnet 20-qubit ensemble Panel C "
            "detuning sweeps (epsilon = 0, Delta/(2*pi) in [-9, 9] MHz)."
        ),
        "model": {
            "source": "theory/data/figure3_parameters.json (five_level)",
            "levels": params_5.levels,
            "duration_ns": params_5.duration_ns,
            "anharmonicity_MHz": params_5.anharmonicity_MHz,
            "omega_ref_MHz": omega_ref_MHz,
            "omega0_MHz": omega0_MHz,
            "kappa": params_5.kappa,
            "carrier_offset_MHz": params_5.carrier_offset_MHz,
            "beta_ns": params_5.beta_ns,
            "q_over_i": float(config["q_over_i"]),
            "detuning_ratio_at_2p5_MHz": 2.5 / omega0_MHz,
            "detuning_ratio_at_9_MHz": 9.0 / omega0_MHz,
            "free_fit_parameters": 0,
        },
        "native_primitive_slope": {
            "window_MHz": [-SLOPE_WINDOW_MHZ, SLOPE_WINDOW_MHZ],
            "measured_runs": prx_slopes,
            "measured_mean_slope_per_MHz": mean_measured_slope,
            "five_level_drag_slope_per_MHz": model_drag_slope,
            "real_drive_no_drag_slope_per_MHz": model_real_slope,
        },
        "uvhs_panel_c_comparison": {
            "job_id": PANEL_C_JOBS["UVHs"],
            "n_detuning_points": int(len(det_exp)),
            "detuning_range_MHz": [float(det_exp[0]), float(det_exp[-1])],
            "sequences": sequence_metrics,
        },
        "versions": {
            "python": platform.python_version(),
            "numpy": np.__version__,
            "scipy": scipy.__version__,
            "matplotlib": matplotlib.__version__,
        },
    }

    return {
        "summary": summary,
        "omega0_MHz": omega0_MHz,
        "det_exp": det_exp,
        "det_dense": det_dense,
        "exp_data": exp_data,
        "model_exp": model_exp,
        "model_dense": model_dense,
        "leakage_exp": leakage_exp,
        "p1_real_exp": p1_real_exp,
        "p1_real_dense": p1_real_dense,
    }


def check_claims(summary: dict) -> None:
    """Assert the quantitative claims reported in Section V."""
    slope_info = summary["native_primitive_slope"]
    # Purely real drive is strictly even in detuning (Appendix B)
    assert abs(slope_info["real_drive_no_drag_slope_per_MHz"]) < 1e-12
    # Native primitive measured slope is ~ -0.0055 MHz^-1 and matched by 5-level DRAG
    for fam, entry in slope_info["measured_runs"].items():
        assert -0.0060 < entry["slope_per_MHz"] < -0.0050, f"Unexpected {fam} slope: {entry}"
    assert abs(slope_info["five_level_drag_slope_per_MHz"] - (-0.00562)) < 5e-5
    assert abs(slope_info["measured_mean_slope_per_MHz"] - (-0.00550)) < 1e-4

    # All four Figure 3 sequences (and all six UVHs Panel C sequences) have RMS < 0.01
    seqs = summary["uvhs_panel_c_comparison"]["sequences"]
    for circuit in ALL_UVHS_CIRCUITS:
        rms = seqs[circuit]["rms_deviation"]
        assert rms < 0.01, f"{circuit} RMS deviation {rms:.5f} >= 0.01"


def render_figure(results: dict, output_dir: Path) -> None:
    summary = results["summary"]
    omega0_MHz = results["omega0_MHz"]
    det_exp = results["det_exp"]
    det_dense = results["det_dense"]
    exp_data = results["exp_data"]
    model_dense = results["model_dense"]
    p1_real_dense = results["p1_real_dense"]
    seq_metrics = summary["uvhs_panel_c_comparison"]["sequences"]
    slope_info = summary["native_primitive_slope"]

    rc = {
        "font.family": "serif",
        "mathtext.fontset": "dejavuserif",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "axes.labelsize": 12,
        "font.size": 12,
        "legend.fontsize": 9.5,
        "xtick.labelsize": 10.5,
        "ytick.labelsize": 10.5,
        "xtick.direction": "in",
        "ytick.direction": "in",
        "xtick.top": False,
        "ytick.right": True,
        "axes.linewidth": 1.0,
        "savefig.dpi": 300,
    }

    with plt.rc_context(rc):
        fig, (ax_a, ax_b) = plt.subplots(
            1, 2, figsize=(11.8, 4.7), layout="constrained",
        )
        try:
            # --- Panel (a): Native PRX detuning tilt vs. DRAG and real-drive models ---
            ax_a.axhline(0.5, linestyle="--", linewidth=1.0, color="#4a5568", alpha=0.75, zorder=1)

            # Primary UVHs run with SEM error bars
            d_s = exp_data["UVHs"]["standard_pi_2"]
            h_s = ax_a.errorbar(
                d_s["detuning_MHz"], d_s["p1_mean"], yerr=d_s["sem"],
                linestyle="none", marker="o", markersize=5.0,
                color="#1f77b4", markeredgecolor="black", markeredgewidth=0.5,
                capsize=2.5, capthick=1.0, elinewidth=1.0, alpha=0.95, zorder=3,
                label="IQM Garnet (UVHs run, $\\pm$SEM)",
            )

            # Secondary runs (UVHa, UVHd) as subtle markers showing run-to-run consistency
            h_sec = []
            for fam, marker, color in (("UVHa", "^", "#6baed6"), ("UVHd", "s", "#9ecae1")):
                d = exp_data[fam]["standard_pi_2"]
                (h_line,) = ax_a.plot(
                    d["detuning_MHz"], d["p1_mean"],
                    linestyle="none", marker=marker, markersize=4.2,
                    color=color, markeredgecolor="#1f4e79", markeredgewidth=0.45,
                    alpha=0.85, zorder=2,
                    label=f"IQM Garnet ({fam} run)",
                )
                h_sec.append(h_line)

            # Nominal 5-level DRAG model
            s_mod = slope_info["five_level_drag_slope_per_MHz"]
            (h_drag,) = ax_a.plot(
                det_dense, model_dense["standard_pi_2"],
                linestyle="-", linewidth=2.0, color="#0b3c5d", zorder=5,
                label=rf"5-level DRAG (slope ${s_mod:.4f}\,\mathrm{{MHz}}^{{-1}}$)",
            )

            # Purely real drive (Omega_Q = 0)
            (h_real,) = ax_a.plot(
                det_dense, p1_real_dense,
                linestyle="-.", linewidth=1.7, color="#555555", zorder=4,
                label=r"Real drive ($\Omega_Q = 0$, slope $0$)",
            )

            # Highlight the |Delta| <= 4 MHz linear slope window subtly
            ax_a.axvspan(-SLOPE_WINDOW_MHZ, SLOPE_WINDOW_MHZ, color="#edf2f7", alpha=0.55, zorder=0)
            s_meas = slope_info["measured_mean_slope_per_MHz"]
            ax_a.text(
                0.03, 0.05,
                rf"Measured mean slope ($|\Delta/2\pi|\leq 4\,\mathrm{{MHz}}$): ${s_meas:.4f}\,\mathrm{{MHz}}^{{-1}}$",
                transform=ax_a.transAxes, fontsize=9.2,
                bbox=dict(facecolor="white", edgecolor="#cbd5e0", alpha=0.92, pad=3.0),
            )
            ax_a.set_xlim(-9.0, 9.0)
            ax_a.set_ylim(0.41, 0.56)
            ax_a.set_xlabel(r"Detuning error $\Delta/2\pi$ [MHz]")
            ax_a.set_ylabel(r"Excited-state population $\langle P_1^{(q)}\rangle_q$")
            ax_a.set_title(r"(a) Native $\mathrm{PRX}(\pi/2, 0)$ tilt ($\epsilon = 0$)", pad=8)
            ax_a.minorticks_on()
            ax_a.grid(True, which="major", linestyle="-", alpha=0.3)
            ax_a.grid(True, which="minor", linestyle=":", alpha=0.2)
            ax_a.legend(
                handles=[h_s, *h_sec, h_drag, h_real],
                frameon=True, facecolor="white", edgecolor="#cbd5e0",
                framealpha=0.94, loc="upper right",
            )

            sec_a = ax_a.secondary_xaxis(
                "top",
                functions=(lambda x: x / omega0_MHz, lambda x: x * omega0_MHz),
            )
            sec_a.set_xlabel(r"Normalized detuning $\Delta/\Omega_0$", labelpad=6)
            sec_a.tick_params(direction="in", labelsize=10.0)
            sec_a.minorticks_on()

            # --- Panel (b): Full +/- 9 MHz comparison for Figure 3 sequences ---
            ax_b.axhline(0.5, linestyle="--", linewidth=1.0, color="#4a5568", alpha=0.75, zorder=1)
            seq_handles = []
            for circuit in FIGURE3_CIRCUITS:
                label, color, marker = UVHS_STYLE[circuit]
                d = exp_data["UVHs"][circuit]
                rms = seq_metrics[circuit]["rms_deviation"]
                ax_b.plot(
                    det_dense, model_dense[circuit],
                    linestyle="-", linewidth=1.8, color=color, alpha=0.95, zorder=3,
                )
                ax_b.errorbar(
                    d["detuning_MHz"], d["p1_mean"], yerr=d["sem"],
                    linestyle="none", marker=marker, markersize=4.8,
                    color=color, markeredgecolor="black", markeredgewidth=0.5,
                    capsize=2.4, capthick=0.95, elinewidth=0.95, alpha=0.92, zorder=4,
                )
                seq_handles.append(Line2D(
                    [], [], color=color, marker=marker, linestyle="-",
                    linewidth=1.8, markersize=5.0, markeredgecolor="black",
                    markeredgewidth=0.5,
                    label=f"{label} (RMS = {rms:.4f})",
                ))

            style_handles = [
                Line2D([], [], color="#333333", marker="o", linestyle="none",
                       markersize=4.8, markeredgecolor="black", markeredgewidth=0.5,
                       label="IQM Garnet (20-qubit mean $\\pm$ SEM)"),
                Line2D([], [], color="#333333", linestyle="-", linewidth=1.8,
                       label="5-level DRAG model (nominal, no fit)"),
            ]
            leg1 = ax_b.legend(
                handles=seq_handles, loc="lower center",
                frameon=True, facecolor="white", edgecolor="#cbd5e0",
                framealpha=0.94, ncol=1,
            )
            ax_b.add_artist(leg1)
            ax_b.legend(
                handles=style_handles, loc="upper center",
                frameon=True, facecolor="white", edgecolor="#cbd5e0",
                framealpha=0.94, fontsize=9.0,
            )

            ax_b.set_xlim(-9.0, 9.0)
            ax_b.set_ylim(0.30, 0.70)
            ax_b.set_xlabel(r"Detuning error $\Delta/2\pi$ [MHz]")
            ax_b.set_ylabel(r"Excited-state population $\langle P_1^{(q)}\rangle_q$")
            ax_b.set_title(r"(b) Nominal 5-level DRAG vs. IQM Garnet ($\epsilon = 0$)", pad=8)
            ax_b.minorticks_on()
            ax_b.grid(True, which="major", linestyle="-", alpha=0.3)
            ax_b.grid(True, which="minor", linestyle=":", alpha=0.2)

            sec_b = ax_b.secondary_xaxis(
                "top",
                functions=(lambda x: x / omega0_MHz, lambda x: x * omega0_MHz),
            )
            sec_b.set_xlabel(r"Normalized detuning $\Delta/\Omega_0$", labelpad=6)
            sec_b.tick_params(direction="in", labelsize=10.0)
            sec_b.minorticks_on()

            output_dir.mkdir(parents=True, exist_ok=True)
            fig.savefig(
                output_dir / "drag_vs_hardware_detuning.pdf",
                bbox_inches="tight",
                metadata={
                    "Title": "Nominal five-level DRAG model vs. IQM Garnet detuning sweeps",
                    "CreationDate": None,
                    "ModDate": None,
                },
            )
            fig.savefig(
                output_dir / "drag_vs_hardware_detuning.png",
                dpi=300,
                bbox_inches="tight",
            )
        finally:
            plt.close(fig)


def write_outputs(results: dict, output_dir: Path) -> None:
    output_dir.mkdir(parents=True, exist_ok=True)
    summary_path = output_dir / "detuning_comparison_summary.json"
    summary_path.write_text(json.dumps(results["summary"], indent=2) + "\n", encoding="utf-8")

    csv_path = output_dir / "detuning_comparison_curves.csv"
    omega0_MHz = results["omega0_MHz"]
    det_exp = results["det_exp"]
    exp_uvhs = results["exp_data"]["UVHs"]

    with csv_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow([
            "circuit",
            "catalog_name",
            "detuning_MHz",
            "detuning_over_omega0",
            "iqm_p1_mean",
            "iqm_sem",
            "model_5lvl_drag_p1",
            "residual_exp_minus_model",
            "model_5lvl_drag_leakage",
            "model_real_drive_p1",
        ])
        for circuit in ALL_UVHS_CIRCUITS:
            seq_name = "UVH1s" if circuit == "standard_pi_2" else circuit
            y_exp = exp_uvhs[circuit]["p1_mean"]
            sem = exp_uvhs[circuit]["sem"]
            y_mod = results["model_exp"][circuit]
            leak = results["leakage_exp"][circuit]
            for i in range(len(det_exp)):
                real_val = f"{results['p1_real_exp'][i]:.10f}" if circuit == "standard_pi_2" else ""
                writer.writerow([
                    circuit,
                    seq_name,
                    f"{det_exp[i]:.6f}",
                    f"{det_exp[i] / omega0_MHz:.10f}",
                    f"{y_exp[i]:.10f}",
                    f"{sem[i]:.10f}",
                    f"{y_mod[i]:.10f}",
                    f"{y_exp[i] - y_mod[i]:+.10f}",
                    f"{leak[i]:.6e}",
                    real_val,
                ])

    render_figure(results, output_dir)


def verify_checked_in_summary(computed_summary: dict, output_dir: Path) -> None:
    summary_path = output_dir / "detuning_comparison_summary.json"
    if not summary_path.exists():
        raise FileNotFoundError(f"Missing checked-in summary: {summary_path}")
    archived = json.loads(summary_path.read_text(encoding="utf-8"))
    comp_slope = computed_summary["native_primitive_slope"]["five_level_drag_slope_per_MHz"]
    arch_slope = archived["native_primitive_slope"]["five_level_drag_slope_per_MHz"]
    assert abs(comp_slope - arch_slope) < 1e-10
    for circuit in ALL_UVHS_CIRCUITS:
        c_rms = computed_summary["uvhs_panel_c_comparison"]["sequences"][circuit]["rms_deviation"]
        a_rms = archived["uvhs_panel_c_comparison"]["sequences"][circuit]["rms_deviation"]
        assert abs(c_rms - a_rms) < 1e-10
    for filename in ("drag_vs_hardware_detuning.pdf", "drag_vs_hardware_detuning.png",
                     "detuning_comparison_curves.csv"):
        if not (output_dir / filename).exists():
            raise FileNotFoundError(f"Missing checked-in output: {output_dir / filename}")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--verify",
        action="store_true",
        help="Verify tolerances and checked-in outputs without rewriting files.",
    )
    args = parser.parse_args()

    config = load_config()
    results = compute_comparison(config)
    summary = results["summary"]
    check_claims(summary)

    if args.verify:
        verify_checked_in_summary(summary, OUTPUT_DIR)
        print("[OK] Verified five-level DRAG vs. IQM Garnet Panel C outputs.")
    else:
        write_outputs(results, OUTPUT_DIR)
        print(f"[OK] Wrote five-level DRAG vs. IQM Garnet outputs to {OUTPUT_DIR}")

    s_info = summary["native_primitive_slope"]
    print(
        f"     PRX slope (|Delta/2pi| <= {SLOPE_WINDOW_MHZ:.0f} MHz): "
        f"measured mean = {s_info['measured_mean_slope_per_MHz']:.5f} MHz^-1, "
        f"5-level DRAG = {s_info['five_level_drag_slope_per_MHz']:.5f} MHz^-1, "
        f"real drive = {s_info['real_drive_no_drag_slope_per_MHz']:.2e} MHz^-1"
    )
    seqs = summary["uvhs_panel_c_comparison"]["sequences"]
    for circuit in FIGURE3_CIRCUITS:
        print(f"     {circuit:14s}: RMS = {seqs[circuit]['rms_deviation']:.5f} "
              f"(max |diff| = {seqs[circuit]['max_abs_deviation']:.5f})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
