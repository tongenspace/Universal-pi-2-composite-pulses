"""Compare the zero-fit five-level DRAG model (Sec. IV C) with the IQM Garnet data.

Evaluates all 72 measured curves of Figs. 4 and 5 (3 families x 6 circuits x 4 sweeps)
using the calibrated five-level DRAG model in theory/uvh_validation/drag.py and the
tabulated phase catalog in theory/data/pulses.json.

Run from the repository root:
    python model_vs_hardware/reproduce.py
"""
import argparse
import glob
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parent
if str(REPO / "theory") not in sys.path:
    sys.path.insert(0, str(REPO / "theory"))

from uvh_validation.drag import (
    drag_primitive,
    parameters_from_config,
    populations as drag_populations,
)

SWEEPS = {
    "A": ("eta", 0.0, "eta sweep, Delta/2pi = 0"),
    "B": ("eta", 2.5, "eta sweep, Delta/2pi = 2.5 MHz"),
    "C": ("detuning", 0.0, "Delta sweep, eta = 0"),
    "D": ("detuning", 0.07, "Delta sweep, eta = 0.07"),
}
DENSE = {
    "A": np.linspace(-0.2, 0.2, 161),
    "B": np.linspace(-0.2, 0.2, 161),
    "C": np.linspace(-9.0, 9.0, 181),
    "D": np.linspace(-9.0, 9.0, 181),
}

BLUE = "#257de0"
ORANGE = "#f47230"
RC = {
    "font.family": "serif",
    "mathtext.fontset": "dejavuserif",
    "pdf.fonttype": 42,
    "font.size": 8,
    "axes.labelsize": 8,
    "xtick.labelsize": 6.5,
    "ytick.labelsize": 6.5,
    "xtick.direction": "in",
    "ytick.direction": "in",
    "axes.linewidth": 0.6,
    "legend.fontsize": 7.5,
}
DETUNING = dict(
    panels=("C", "D"),
    xcol="detuning_MHz",
    xlabel=r"$\Delta/2\pi$ (MHz)",
    ylim=(0.05, 0.85),
    yticks=[0.1, 0.3, 0.5, 0.7],
    xticks=[-8, 0, 8],
    conditions=(r"$\eta=0$", r"$\eta=0.07$"),
)
AMPLITUDE = dict(
    panels=("A", "B"),
    xcol="eta",
    xlabel=r"$\eta$",
    ylim=(0.30, 0.70),
    yticks=[0.35, 0.5, 0.65],
    xticks=[-0.1, 0, 0.1],
    conditions=(r"$\Delta=0$", r"$\Delta/2\pi=2.5$ MHz"),
)


def load_inputs(repo):
    cfg = json.loads((repo / "theory/data/figure3_parameters.json").read_text(encoding="utf-8"))
    catalog = json.loads((repo / "theory/data/pulses.json").read_text(encoding="utf-8"))["sequences"]
    files = sorted(glob.glob(str(repo / "experiment/data/processed/figure_data/*.csv")))
    if not files:
        raise FileNotFoundError("No figure_data CSVs found; run experiment/reproduce.py first.")
    data = pd.concat((pd.read_csv(f) for f in files), ignore_index=True)
    return cfg, catalog, data


def circuit_phases(catalog, circuit, sign=+1):
    name = "UVH1s" if circuit == "standard_pi_2" else circuit
    return sign * np.pi * np.array([float(x) for x in catalog[name]["phases_pi"]])


def circuit_order(df, family):
    seqs = [c for c in df[df.family == family].circuit.unique() if c != "standard_pi_2"]
    return ["standard_pi_2"] + sorted(seqs, key=lambda s: int(s[3:-1]))


def circuit_label(circuit):
    return r"PRX($\pi/2$, 0)" if circuit == "standard_pi_2" else circuit


def primitive(amplitude_ratio, detuning_MHz, params):
    """Evaluate the five-level DRAG primitive propagator (rad/ns, hbar = 1)."""
    omega0_MHz = params.omega0 / (2 * np.pi) * 1000.0
    detuning_ratio = np.asarray(detuning_MHz, dtype=float) / omega0_MHz
    return drag_primitive(amplitude_ratio, detuning_ratio, params, rtol=2e-11, atol=2e-13)


def sweep_primitives(panel, x, params):
    kind, fixed, _ = SWEEPS[panel]
    if kind == "eta":
        return primitive(1.0 + x, np.full_like(x, fixed), params)
    return primitive(np.full_like(x, 1.0 + fixed), x, params)


def compare(cfg, catalog, data, *, include_dense=True):
    """Compare model and hardware curves for tabulated (+1) and negated (-1) phases."""
    params = parameters_from_config(cfg, "five_level")
    rows, rows_negated, curves = [], [], []

    for panel, (kind, _, desc) in SWEEPS.items():
        xcol = "eta" if kind == "eta" else "detuning_MHz"
        sub = data[data.panel == panel]
        x_exp = np.sort(sub[xcol].unique())
        u_exp = sweep_primitives(panel, x_exp, params)
        u_dense = sweep_primitives(panel, DENSE[panel], params) if include_dense else None

        for family in "sad":
            fam = sub[sub.family == family]
            for circuit in circuit_order(fam, family):
                d = fam[fam.circuit == circuit].sort_values(xcol)
                y_exp = d.p1_mean.to_numpy()

                _, model, leak = drag_populations(u_exp, circuit_phases(catalog, circuit, +1))
                resid = y_exp - model
                rows.append(dict(
                    panel=panel, sweep=desc, family=family, job_id=d.job_id.iloc[0],
                    circuit=circuit, n_points=len(d), rms=np.sqrt(np.mean(resid ** 2)),
                    max_abs=np.abs(resid).max(), mean_signed=resid.mean(),
                    mean_sem=d.sem_across_qubits.mean(), max_model_leakage=leak.max(),
                ))

                _, model_neg, leak_neg = drag_populations(u_exp, circuit_phases(catalog, circuit, -1))
                resid_neg = y_exp - model_neg
                rows_negated.append(dict(
                    panel=panel, sweep=desc, family=family, job_id=d.job_id.iloc[0],
                    circuit=circuit, n_points=len(d), rms=np.sqrt(np.mean(resid_neg ** 2)),
                    max_abs=np.abs(resid_neg).max(), mean_signed=resid_neg.mean(),
                    mean_sem=d.sem_across_qubits.mean(), max_model_leakage=leak_neg.max(),
                ))

                if include_dense:
                    _, model_dense, _ = drag_populations(u_dense, circuit_phases(catalog, circuit, +1))
                    curves.extend(
                        dict(panel=panel, family=family, circuit=circuit, x=x, model_p1=y)
                        for x, y in zip(DENSE[panel], model_dense)
                    )

    return pd.DataFrame(rows), pd.DataFrame(rows_negated), pd.DataFrame(curves)


def draw_panel(ax, data, curves, family, circuit, style):
    ax.axhline(0.5, color="0.75", lw=0.5, zorder=0)
    for panel, col, marker, cond in zip(style["panels"], (BLUE, ORANGE), ("o", "s"), style["conditions"]):
        d = data[(data.family == family) & (data.panel == panel) & (data.circuit == circuit)].sort_values(style["xcol"])
        m = curves[(curves.family == family) & (curves.panel == panel) & (curves.circuit == circuit)].sort_values("x")
        ax.plot(m.x, m.model_p1, color=col, lw=0.9, zorder=4, label=f"{cond}, model")
        ax.errorbar(
            d[style["xcol"]], d.p1_mean, yerr=d.sem_across_qubits,
            fmt=marker, ms=2.2, mfc="white", mec=col, mew=0.6,
            ecolor=col, elinewidth=0.5, capsize=0, zorder=3,
            label=f"{cond}, IQM Garnet",
        )
    ax.text(0.05, 0.94, circuit_label(circuit), transform=ax.transAxes, ha="left", va="top", fontsize=6.8)
    ax.set_ylim(*style["ylim"])
    ax.set_yticks(style["yticks"])
    ax.set_xticks(style["xticks"])
    ax.tick_params(length=2)


def save_figure(fig, path):
    fig.savefig(path.with_suffix(".pdf"))
    fig.savefig(path.with_suffix(".png"), dpi=300)
    plt.close(fig)


def figure_all(data, curves, style, path):
    with plt.rc_context(RC):
        fig, axs = plt.subplots(3, 6, figsize=(7.0, 4.3), sharex=True, sharey=True)
        for i, (family, name) in enumerate((("s", "UVHs"), ("a", "UVHa"), ("d", "UVHd"))):
            for j, circuit in enumerate(circuit_order(data, family)):
                draw_panel(axs[i, j], data, curves, family, circuit, style)
                if j == 0:
                    axs[i, j].set_ylabel(name + "\n" + r"$\langle P_1^{(q)}\rangle_q$")
                if i == 2:
                    axs[i, j].set_xlabel(style["xlabel"])
        handles, labels = axs[0, 0].get_legend_handles_labels()
        fig.legend(
            handles, labels, loc="upper center", ncol=4, frameon=False,
            bbox_to_anchor=(0.5, 1.005), handlelength=1.6, columnspacing=1.2,
        )
        fig.subplots_adjust(left=0.10, right=0.995, bottom=0.095, top=0.93, wspace=0.08, hspace=0.08)
        save_figure(fig, path)


def worst_detuning_curve(metrics):
    det = metrics[metrics.panel.isin(["C", "D"])]
    return det.loc[det.rms.idxmax(), ["family", "circuit"]].tolist()


def figure_representative(data, curves, metrics, path):
    """Representative detuning subset shown in Fig. 6 (Appendix C)."""
    worst_family, worst_circuit = worst_detuning_curve(metrics)
    layout = [
        [("s", "standard_pi_2"), ("s", "UVH5s"), ("a", "UVH4a"), ("d", "UVH4d")],
        [(worst_family, worst_circuit), ("s", "UVH13s"), ("a", "UVH8a"), ("d", "UVH8d")],
    ]
    style = dict(DETUNING, ylim=(0.30, 0.85), yticks=[0.3, 0.5, 0.7])
    with plt.rc_context(RC):
        fig, axs = plt.subplots(2, 4, figsize=(7.0, 3.1), sharex=True, sharey=True)
        for i, row in enumerate(layout):
            for j, (family, circuit) in enumerate(row):
                draw_panel(axs[i, j], data, curves, family, circuit, style)
                if j == 0:
                    axs[i, j].set_ylabel(r"$\langle P_1^{(q)}\rangle_q$")
                if i == 1:
                    axs[i, j].set_xlabel(style["xlabel"])
        handles, labels = axs[0, 0].get_legend_handles_labels()
        fig.legend(
            handles, labels, loc="upper center", ncol=4, frameon=False,
            bbox_to_anchor=(0.5, 1.01), handlelength=1.6, columnspacing=1.2,
        )
        fig.subplots_adjust(left=0.075, right=0.995, bottom=0.13, top=0.90, wspace=0.08, hspace=0.08)
        save_figure(fig, path)


def appendix_table(metrics):
    """Generate the LaTeX tabular for Table II (RMS deviation x 10^3 per curve)."""
    blocks = []
    for family in "sad":
        rows = []
        for circuit in circuit_order(metrics, family):
            r = metrics[(metrics.family == family) & (metrics.circuit == circuit)].set_index("panel").rms * 1e3
            label = r"PRX($\pi/2,0$)" if circuit == "standard_pi_2" else circuit
            rows.append(f"{label} & " + " & ".join(f"{r[p]:.1f}" for p in "ABCD"))
        blocks.append(rows)
    body = "\n".join(" & & ".join(block[i] for block in blocks) + r"\\" for i in range(len(blocks[0])))
    head = r"""\begin{tabular}{lcccc@{\hspace{1.5em}}c@{\hspace{1.5em}}lcccc@{\hspace{1.5em}}c@{\hspace{1.5em}}lcccc}
\multicolumn{5}{c}{UVHs family} & &
\multicolumn{5}{c}{UVHa family} & &
\multicolumn{5}{c}{UVHd family}\\
& \multicolumn{4}{c}{RMS ($\times10^{-3}$)} & & &
\multicolumn{4}{c}{RMS ($\times10^{-3}$)} & & &
\multicolumn{4}{c}{RMS ($\times10^{-3}$)}\\
\cline{2-5}\cline{8-11}\cline{14-17}
Sequence & A & B & C & D & & Sequence & A & B & C & D & & Sequence & A & B & C & D\\
\hline
"""
    return head + body + "\n\\end{tabular}\n"


def native_slope(x, y, window=4.0):
    mask = np.abs(x) <= window + 1e-12
    return float(np.polyfit(x[mask], y[mask], 1)[0])


def summarize(cfg, data, metrics, metrics_negated):
    det = np.sort(data[data.panel == "C"].detuning_MHz.unique())
    params = parameters_from_config(cfg, "five_level")
    _, model_native, _ = drag_populations(primitive(np.ones_like(det), det, params), [0.0])
    measured = {
        f: native_slope(
            det,
            data[(data.panel == "C") & (data.family == f) & (data.circuit == "standard_pi_2")]
            .sort_values("detuning_MHz")
            .p1_mean.to_numpy(),
        )
        for f in "sad"
    }
    unrestricted = metrics.family != "s"
    return {
        "n_curves": int(len(metrics)),
        "rms_min": float(metrics.rms.min()),
        "rms_median": float(metrics.rms.median()),
        "rms_max": float(metrics.rms.max()),
        "worst_curve": metrics.loc[metrics.rms.idxmax(), ["panel", "family", "circuit"]].tolist(),
        "n_rms_below_0p01": int((metrics.rms < 0.01).sum()),
        "max_abs_residual": float(metrics.max_abs.max()),
        "mean_signed_range": [float(metrics.mean_signed.min()), float(metrics.mean_signed.max())],
        "max_model_leakage": float(metrics.max_model_leakage.max()),
        "native_slope_per_MHz": {"model": native_slope(det, model_native), "measured": measured},
        "phase_convention_test": {
            "rms_max_unrestricted_tabulated": float(metrics[unrestricted].rms.max()),
            "rms_max_unrestricted_negated": float(metrics_negated[metrics_negated.family != "s"].rms.max()),
        },
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--repo", type=Path, default=REPO, help="Repository root directory.")
    parser.add_argument("--out", type=Path, default=HERE / "results", help="Output directory.")
    args = parser.parse_args()

    cfg, catalog, data = load_inputs(args.repo)
    (args.out / "figures").mkdir(parents=True, exist_ok=True)

    metrics, metrics_negated, curves = compare(cfg, catalog, data, include_dense=True)
    metrics.to_csv(args.out / "metrics.csv", index=False, float_format="%.6g")
    curves.to_csv(args.out / "model_curves.csv", index=False, float_format="%.8g")
    (args.out / "appendix_table.tex").write_text(appendix_table(metrics), encoding="utf-8")

    summary = summarize(cfg, data, metrics, metrics_negated)
    (args.out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")

    figure_representative(data, curves, metrics, args.out / "figures/appendix_detuning_representative")
    figure_all(data, curves, DETUNING, args.out / "figures/all_detuning_sweeps")
    figure_all(data, curves, AMPLITUDE, args.out / "figures/all_amplitude_sweeps")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
