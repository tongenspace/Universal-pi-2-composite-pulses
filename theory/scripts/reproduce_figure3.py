"""Verify or regenerate Figure 3 (two- and five-level cosine-DRAG contours).

Uses theory/data/figure3_parameters.json and theory/data/pulses.json as the
single source of truth.

Modes:
  --verify              Validate parameters, check ODE propagators against the
                        archived Figure 3 grids/diagnostics, and exit 0 on pass.
  --plot-from-archive   Also re-render figure_3_iqm_two_vs_five_level_drag.pdf
                        from the archived 401x401 population grids.
  --recompute           Recompute the full 401x401 two- and five-level grids,
                        three-level nominal diagnostics, checks, and PDFs from
                        scratch (~20 min on a desktop CPU).
"""
import argparse
import json
import platform
import sys
from pathlib import Path
from time import perf_counter

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import scipy
from scipy.interpolate import RectBivariateSpline
from scipy.optimize import least_squares

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from uvh_validation.catalog import FIGURE3, phases as catalog_phases
from uvh_validation.drag import (
    calibration_residual,
    configuration_issues,
    drag_primitive,
    envelopes as phys_envelopes,
    parameters_from_config,
    populations as drag_populations,
)
from uvh_validation.su2 import final_state

CONFIG_PATH = ROOT / "data/figure3_parameters.json"
OUTPUT_DIR = ROOT / "results/figure_3"
ARTIFACT_DIR = OUTPUT_DIR / "artifacts/iqm_drag"
MODEL_KEY_BY_LEVELS = {2: "two_level", 3: "three_level_nominal_diagnostic", 5: "five_level"}


def load_config():
    config = json.loads(CONFIG_PATH.read_text(encoding="utf-8"))
    issues = configuration_issues(config)
    if issues:
        raise ValueError("Invalid Figure 3 parameter configuration:\n" + "\n".join(issues))
    return config


def render_contour_figure(detuning_axis, amplitude_axis, populations, sequence_names,
                          calibrations, config, *, plot_grid_size=2401,
                          figure_path=None, preview_path=None):
    figure_path = figure_path or (OUTPUT_DIR / "figure_3_iqm_two_vs_five_level_drag.pdf")
    preview_path = preview_path or (ARTIFACT_DIR / "figure_3.png")
    contour_levels = np.logspace(-6, -1, 6)
    colors = ("#9467bd", "#ff7f0e", "#1f77b4", "#d62728", "#2ca02c", "#17becf")
    linestyles = (
        "solid",
        (0, (6, 2)),
        (0, (1, 1.6)),
        (0, (5, 1.5, 1, 1.5)),
        (0, (2.4, 1.4)),
        (0, (6, 1.5, 1, 1.5, 1, 1.5)),
    )
    fine_x = np.linspace(-0.2, 0.2, plot_grid_size)
    fine_ratio = np.linspace(0.8, 1.2, plot_grid_size)
    plot_style = {
        "font.family": "STIXGeneral",
        "mathtext.fontset": "stix",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
    }
    level_counts = (2, 5)
    splines = {
        levels: [
            RectBivariateSpline(amplitude_axis, detuning_axis, populations[levels][i, :, :, 1] - 0.5)
            for i in range(len(sequence_names))
        ]
        for levels in level_counts
    }
    with plt.rc_context(plot_style):
        fig, axes = plt.subplots(
            len(sequence_names), 2, squeeze=False, sharex=True, sharey=True,
            figsize=(7.1, 2.95 * len(sequence_names) + 0.35), layout="constrained",
        )
        try:
            for column, levels in enumerate(level_counts):
                for row, name in enumerate(sequence_names):
                    ax = axes[row, column]
                    signed_error = np.asarray(splines[levels][row](fine_ratio, fine_x))
                    low, high = np.min(signed_error), np.max(signed_error)
                    for level, color, dash in zip(contour_levels, colors, linestyles, strict=True):
                        signed = [v for v in (-level, level) if low < v < high]
                        if signed:
                            ax.contour(
                                fine_x, fine_ratio, signed_error, levels=signed,
                                colors=[color], linestyles=[dash], linewidths=1.15,
                            )
                    ax.text(
                        0.035, 0.965, name, transform=ax.transAxes,
                        va="top", ha="left", fontsize=14.0, fontweight="semibold",
                        bbox=dict(facecolor="white", edgecolor="none", alpha=0.9, pad=1.5),
                    )
                    ax.set(
                        xlim=(-0.2, 0.2), ylim=(0.8, 1.2),
                        xticks=np.linspace(-0.2, 0.2, 5), yticks=np.linspace(0.8, 1.2, 5),
                    )
                    ax.set_box_aspect(0.88)
                    ax.minorticks_on()
                    ax.tick_params(
                        which="major", direction="in", top=True, right=True,
                        labelbottom=True, labelleft=True, labelsize=12, length=3.5, width=0.7,
                    )
                    ax.tick_params(
                        which="minor", direction="in", top=True, right=True,
                        length=1.8, width=0.5,
                    )
            for ax in axes[:, 0]:
                ax.set_ylabel(r"Rabi frequency $\Omega/\Omega_0$", fontsize=15.0)
            for ax in axes[-1, :]:
                ax.set_xlabel(r"Detuning $\Delta/\Omega_0$", fontsize=15)
            handles = [
                Line2D([], [], color=color, linestyle=dash, linewidth=1.3,
                       label=rf"$10^{{{int(np.log10(level))}}}$")
                for level, color, dash in zip(contour_levels, colors, linestyles, strict=True)
            ]
            axes.flat[0].legend(
                handles=handles, loc="lower right", ncol=3,
                fontsize=12.0, title_fontsize=1.0,
                handlelength=2.3, handletextpad=0.45, columnspacing=0.8,
                labelspacing=0.15, borderpad=0.3, frameon=True,
                facecolor="white", edgecolor=".65", framealpha=0.97,
            )
            figure_path.parent.mkdir(parents=True, exist_ok=True)
            preview_path.parent.mkdir(parents=True, exist_ok=True)
            fig.savefig(figure_path, bbox_inches="tight", metadata={
                "Title": f"Cosine-DRAG sequences with Q/I = {config['q_over_i']}",
                "Subject": json.dumps(dict(
                    q_over_i=config["q_over_i"], drag=config["drag_coefficient"],
                    grid=len(detuning_axis), plot_grid=plot_grid_size, calibrations=calibrations,
                )),
                "CreationDate": None, "ModDate": None,
            })
            fig.savefig(preview_path, dpi=180, bbox_inches="tight")
        finally:
            plt.close(fig)
    return splines


def verify_archive(config, *, plot_from_archive=False):
    run_path = ARTIFACT_DIR / "run.json"
    npz_path = ARTIFACT_DIR / "figure_3_data.npz"
    run = json.loads(run_path.read_text(encoding="utf-8"))
    archive = np.load(npz_path, allow_pickle=False)
    ideal_primitive = np.array([[1, -1j], [-1j, 1]], dtype=complex) / np.sqrt(2)
    by_key = {(row["levels"], row["sequence"]): row for row in run["nominal_results"]}
    omega_ref_MHz = float(config["omega_ref_MHz"])

    for levels, model_key in MODEL_KEY_BY_LEVELS.items():
        params = parameters_from_config(config, model_key)
        cal = run["calibrations"][str(levels)]
        assert abs(cal["gain"] - params.kappa) < 1e-12
        assert abs(cal["offset"] * omega_ref_MHz - params.carrier_offset_MHz) < 1e-10
        u_nom = drag_primitive(1.0, 0.0, params, rtol=2e-12, atol=2e-14)
        res = calibration_residual(u_nom)
        assert np.max(np.abs(res)) < 1e-11, f"Calibration residual too large for {model_key}: {res}"
        prop_diff = float(np.max(np.abs(u_nom - archive[f"nominal_propagators_{levels}"])))
        assert prop_diff < 2e-10, f"Nominal propagator mismatch for {model_key}: {prop_diff}"
        for name in FIGURE3:
            p = catalog_phases(name)
            state = final_state(u_nom, p)
            p0, p1, leakage = drag_populations(u_nom, p)
            fidelity = float(abs(np.vdot(final_state(ideal_primitive, p), state[:2])) ** 2)
            ref = by_key[(levels, name)]
            assert abs(p1 - ref["P1"]) < 1e-10
            assert abs(leakage - ref["leakage"]) < 1e-10
            assert abs(fidelity - ref["state_fidelity"]) < 1e-10
            assert abs(p0 + p1 + leakage - 1.0) < 1e-10
        print(f"[OK] {model_key} (L={levels}): kappa={params.kappa:.10f}, "
              f"offset={params.carrier_offset_MHz:.6f} MHz, max|U-U_arch|={prop_diff:.2e}")

    check_points = archive["check_points"]
    sample_indices = np.array([0, 4, 12, 20, 24, 30, 100])
    det = check_points[sample_indices, 0]
    amp = check_points[sample_indices, 1]
    for levels, model_key in ((2, "two_level"), (5, "five_level")):
        params = parameters_from_config(config, model_key)
        u_off = drag_primitive(amp, det, params, rtol=2e-12, atol=2e-14)
        off_diff = float(np.max(np.abs(u_off - archive[f"check_propagators_{levels}"][sample_indices])))
        assert off_diff < 2e-9, f"Off-nominal mismatch for {model_key}: {off_diff}"
        print(f"[OK] {model_key} off-nominal check ({len(sample_indices)} pts): max|U-U_arch|={off_diff:.2e}")

    if plot_from_archive:
        pops = {2: archive["populations_2"], 5: archive["populations_5"]}
        render_contour_figure(
            archive["detuning_axis"], archive["amplitude_axis"], pops,
            tuple(run["sequence_names"]), run["calibrations"], config,
            plot_grid_size=int(run["plot_grid"]),
        )
        print(f"[OK] Re-rendered {OUTPUT_DIR / 'figure_3_iqm_two_vs_five_level_drag.pdf'}")


def recompute_all(config, *, grid_size=401, plot_grid_size=2401, batch_size=256):
    duration_ns = float(config["duration_ns"])
    omega_ref_MHz = float(config["omega_ref_MHz"])
    anharmonicity_MHz = float(config["anharmonicity_MHz"])
    beta_ns = float(config["two_level"]["beta_ns"])
    sequence_names = tuple(FIGURE3)
    seq_phases = {name: catalog_phases(name) for name in sequence_names}
    ideal_primitive = np.array([[1, -1j], [-1j, 1]], dtype=complex) / np.sqrt(2)
    ideal_states = np.array([final_state(ideal_primitive, seq_phases[n]) for n in sequence_names])

    calibrations = {}
    params_by_levels = {}
    nominal_propagators, nominal_states = {}, {}
    nominal_rows, nominal_checks = [], {}

    for levels, model_key in MODEL_KEY_BY_LEVELS.items():
        params = parameters_from_config(config, model_key)
        params_by_levels[levels] = params
        calibrations[levels] = dict(
            gain=float(params.kappa),
            offset=float(params.carrier_offset_MHz / omega_ref_MHz),
        )
        u_nom = drag_primitive(1.0, 0.0, params, rtol=1e-12, atol=1e-14)
        u_tight = drag_primitive(1.0, 0.0, params, rtol=2e-13, atol=2e-15)
        states = np.array([final_state(u_nom, seq_phases[n]) for n in sequence_names])
        tight_states = np.array([final_state(u_tight, seq_phases[n]) for n in sequence_names])
        pop_change = float(np.max(np.abs(np.abs(states) ** 2 - np.abs(tight_states) ** 2)))
        norm_defect = float(np.max(np.abs((np.abs(states) ** 2).sum(axis=1) - 1.0)))
        cal_res = float(np.max(np.abs(calibration_residual(u_nom))))
        assert pop_change < 2e-9 and norm_defect < 2e-9 and cal_res < 5e-12
        nominal_propagators[levels] = u_nom
        nominal_states[levels] = states
        nominal_checks[levels] = dict(
            max_population_change=pop_change,
            max_norm_defect=norm_defect,
            calibration_residual=cal_res,
        )
        for idx, name in enumerate(sequence_names):
            pop = np.abs(states[idx]) ** 2
            leakage = float(pop[2:].sum())
            fidelity = float(abs(np.vdot(ideal_states[idx], states[idx, :2])) ** 2)
            nominal_rows.append(dict(
                levels=levels, sequence=name, P1=float(pop[1]),
                population_error=float(abs(pop[1] - 0.5)),
                leakage=leakage, state_fidelity=fidelity,
            ))

    detuning_axis = np.linspace(-0.2, 0.2, grid_size)
    amplitude_axis = np.linspace(0.8, 1.2, grid_size)
    x_grid, ratio_grid = np.meshgrid(detuning_axis, amplitude_axis)
    x_points, ratio_points = x_grid.ravel(), ratio_grid.ravel()
    populations, sweep_checks = {}, {}

    for levels in (2, 5):
        started = perf_counter()
        params = params_by_levels[levels]
        values = np.empty((len(sequence_names), len(x_points), levels))
        max_unitarity = max_norm_defect = 0.0
        for start in range(0, len(x_points), batch_size):
            stop = min(start + batch_size, len(x_points))
            u = drag_primitive(ratio_points[start:stop], x_points[start:stop], params,
                               rtol=2e-11, atol=2e-13, batch_size=batch_size)
            defect = u.conj().swapaxes(-1, -2) @ u - np.eye(levels)
            max_unitarity = max(max_unitarity, float(np.max(np.abs(defect))))
            for idx, name in enumerate(sequence_names):
                pop = np.abs(final_state(u, seq_phases[name])) ** 2
                values[idx, start:stop] = pop
                max_norm_defect = max(max_norm_defect, float(np.max(np.abs(pop.sum(axis=1) - 1.0))))
        assert max_unitarity < 2e-9 and max_norm_defect < 2e-9
        populations[levels] = values.reshape(len(sequence_names), grid_size, grid_size, levels)
        sweep_checks[levels] = dict(
            seconds=perf_counter() - started,
            max_unitarity_defect=max_unitarity,
            max_norm_defect=max_norm_defect,
        )
        print(f"[OK] Recomputed L={levels} ({grid_size}x{grid_size}) in {sweep_checks[levels]['seconds']:.1f}s")

    render_contour_figure(
        detuning_axis, amplitude_axis, populations, sequence_names,
        calibrations, config, plot_grid_size=plot_grid_size,
    )
    metadata = dict(
        model=dict(
            duration_ns=duration_ns, duration=float(np.pi),
            anharmonicity=anharmonicity_MHz / omega_ref_MHz,
            i_coefficient=config["waveform_i_coefficient"],
            q_coefficient=config["waveform_q_coefficient"],
            q_over_i=config["q_over_i"], drag=config["drag_coefficient"],
            levels=[2, 5], nominal_levels=[2, 3, 5],
        ),
        grid=grid_size, plot_grid=plot_grid_size, batch_size=batch_size,
        rtol=2e-11, atol=2e-13,
        sequence_names=list(sequence_names), plot_names=list(sequence_names),
        phases_rad={n: p.tolist() for n, p in seq_phases.items()},
        calibrations={str(k): v for k, v in calibrations.items()},
        sweep_checks={str(k): v for k, v in sweep_checks.items()},
        nominal_results=nominal_rows,
        nominal_checks={str(k): v for k, v in nominal_checks.items()},
        state_fidelity_definition="Squared overlap with the same phase sequence of ideal Rx(pi/2) pulses acting on |0>; no renormalization",
        versions=dict(python=platform.python_version(), numpy=np.__version__,
                      scipy=scipy.__version__, matplotlib=matplotlib.__version__),
    )
    ARTIFACT_DIR.mkdir(parents=True, exist_ok=True)
    arrays = dict(detuning_axis=detuning_axis, amplitude_axis=amplitude_axis,
                  ideal_states=ideal_states, metadata=np.array(json.dumps(metadata)))
    for levels in (2, 5):
        arrays[f"populations_{levels}"] = populations[levels]
    for levels in (2, 3, 5):
        arrays[f"nominal_propagators_{levels}"] = nominal_propagators[levels]
        arrays[f"nominal_states_{levels}"] = nominal_states[levels]
    np.savez_compressed(ARTIFACT_DIR / "figure_3_data.npz", **arrays)
    (ARTIFACT_DIR / "run.json").write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    print(f"[OK] Saved Figure 3 outputs under {OUTPUT_DIR}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true", help="Verify parameters against archived Figure 3 data.")
    parser.add_argument("--plot-from-archive", action="store_true", help="Also re-render the Figure 3 PDF from archive.")
    parser.add_argument("--recompute", action="store_true", help="Recompute full 401x401 Figure 3 grids from scratch.")
    parser.add_argument("--grid-size", type=int, default=401)
    parser.add_argument("--plot-grid-size", type=int, default=2401)
    args = parser.parse_args()
    config = load_config()
    if args.recompute:
        recompute_all(config, grid_size=args.grid_size, plot_grid_size=args.plot_grid_size)
    else:
        verify_archive(config, plot_from_archive=args.plot_from_archive)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
