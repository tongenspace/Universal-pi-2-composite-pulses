"""Fixed-parameter multilevel DRAG propagation for Figure 3.

Time is in ns; all internal frequencies are angular frequencies in rad/ns
(hbar = 1). Supports the two- and five-level Figure 3 contour models as well as
the three-level nominal diagnostic model.
"""
from dataclasses import dataclass
import numpy as np
from scipy.integrate import solve_ivp
from .su2 import final_state

MODEL_LEVELS = {
    "two_level": 2,
    "three_level_nominal_diagnostic": 3,
    "five_level": 5,
}
REQUIRED_CONTOUR_MODELS = ("two_level", "five_level")


@dataclass(frozen=True)
class DragParameters:
    levels: int
    duration_ns: float
    anharmonicity_MHz: float
    kappa: float
    carrier_offset_MHz: float
    beta_ns: float

    def __post_init__(self):
        if not isinstance(self.levels, int) or self.levels < 2:
            raise ValueError("An integer level count >= 2 is required.")
        values = [self.duration_ns, self.anharmonicity_MHz, self.kappa,
                  self.carrier_offset_MHz, self.beta_ns]
        if not np.all(np.isfinite(values)) or self.duration_ns <= 0 or self.kappa <= 0:
            raise ValueError("Finite parameters with positive duration_ns and positive kappa are required.")

    @property
    def omega0(self):
        return self.kappa * np.pi / self.duration_ns


def _check_model_entry(issues, config, model):
    entry = config.get(model)
    if not isinstance(entry, dict):
        issues.append(f"{model}: parameter block missing")
        return
    for key in ("kappa", "carrier_offset_MHz", "beta_ns"):
        value = entry.get(key)
        if not isinstance(value, (int, float)) or isinstance(value, bool) or not np.isfinite(value):
            issues.append(f"{model}.{key}: finite numerical value required")
    kappa = entry.get("kappa")
    if isinstance(kappa, (int, float)) and not isinstance(kappa, bool) and kappa <= 0:
        issues.append(f"{model}.kappa: must be positive")


def configuration_issues(config):
    issues = []
    for key in ("duration_ns", "anharmonicity_MHz", "omega_ref_MHz"):
        value = config.get(key)
        if not isinstance(value, (int, float)) or isinstance(value, bool) or not np.isfinite(value):
            issues.append(f"{key}: finite numerical value required")
    for key in ("duration_ns", "omega_ref_MHz"):
        value = config.get(key)
        if isinstance(value, (int, float)) and not isinstance(value, bool) and value <= 0:
            issues.append(f"{key}: must be positive")
    for model in REQUIRED_CONTOUR_MODELS:
        _check_model_entry(issues, config, model)
    if "three_level_nominal_diagnostic" in config:
        _check_model_entry(issues, config, "three_level_nominal_diagnostic")
    return issues


def parameters_from_config(config, model):
    issues = configuration_issues(config)
    if issues:
        raise ValueError("Invalid Figure 3 parameter configuration:\n" + "\n".join(issues))
    if model not in MODEL_LEVELS:
        raise KeyError(f"Unsupported model {model!r}; expected one of {tuple(MODEL_LEVELS)}")
    entry = config[model]
    return DragParameters(
        levels=MODEL_LEVELS[model],
        duration_ns=float(config["duration_ns"]),
        anharmonicity_MHz=float(config["anharmonicity_MHz"]),
        kappa=float(entry["kappa"]),
        carrier_offset_MHz=float(entry["carrier_offset_MHz"]),
        beta_ns=float(entry["beta_ns"]),
    )


def envelopes(t, amplitude_ratio, params):
    """Return in-phase and derivative-quadrature envelopes Omega_I(t), Omega_Q(t)."""
    peak = np.asarray(amplitude_ratio) * params.omega0
    theta = np.pi * t / params.duration_ns
    in_phase = peak * np.sin(theta)**2
    derivative = peak * np.pi / params.duration_ns * np.sin(2 * theta)
    return in_phase, params.beta_ns * derivative


def hamiltonian(t, amplitude_ratio, detuning_ratio, params, phase=0.0):
    """Rotating-frame L-level transmon Hamiltonian H(t)/hbar in rad/ns."""
    a, d = np.broadcast_arrays(amplitude_ratio, detuning_ratio)
    in_phase, quadrature = envelopes(t, a, params)
    coupling = (in_phase + 1j * quadrature) * np.exp(1j * phase)
    delta = 2 * np.pi * params.carrier_offset_MHz / 1000 + d * params.omega0
    anharmonicity = 2 * np.pi * params.anharmonicity_MHz / 1000
    n = np.arange(params.levels)
    h = np.zeros(a.shape + (params.levels, params.levels), dtype=complex)
    h[..., n, n] = -delta[..., None] * n + 0.5 * anharmonicity * n * (n - 1)
    for j in range(params.levels - 1):
        h[..., j, j + 1] = np.sqrt(j + 1) * coupling / 2
        h[..., j + 1, j] = h[..., j, j + 1].conj()
    return h


def drag_primitive(amplitude_ratio, detuning_ratio, params, *, rtol=2e-11,
                   atol=2e-13, max_step_fraction=1/32, batch_size=128):
    """Integrate dU/dt = -i H(t) U over [0, T] using DOP853; return full U(T)."""
    a, d = np.broadcast_arrays(amplitude_ratio, detuning_ratio)
    shape, dimension = a.shape, params.levels
    aflat, dflat = a.ravel(), d.ravel()
    matrices = np.empty((a.size, dimension, dimension), dtype=complex)
    for start in range(0, a.size, batch_size):
        aa, dd = aflat[start:start + batch_size], dflat[start:start + batch_size]
        count = len(aa)
        u0 = np.broadcast_to(np.eye(dimension, dtype=complex), (count, dimension, dimension)).copy()

        def rhs(t, vector):
            u = vector.reshape(count, dimension, dimension)
            return (-1j * (hamiltonian(t, aa, dd, params) @ u)).ravel()

        solution = solve_ivp(rhs, (0, params.duration_ns), u0.ravel(), method="DOP853",
                             rtol=rtol, atol=atol, max_step=params.duration_ns * max_step_fraction,
                             t_eval=[params.duration_ns])
        if not solution.success:
            raise RuntimeError(solution.message)
        matrices[start:start + count] = solution.y[:, -1].reshape(count, dimension, dimension)
    return matrices.reshape(shape + (dimension, dimension))


def calibration_residual(unitary):
    """Return [|U_10|^2 - 1/2, arg(U_00 * conj(U_11))/2] for a single primitive."""
    population_error = abs(unitary[1, 0])**2 - 0.5
    phase_error = np.angle(unitary[0, 0] * unitary[1, 1].conj()) / 2
    return np.array([population_error, phase_error], dtype=float)


def populations(primitive, phases):
    """Return P0, P1, and total leakage sum_{n>=2} P_n without renormalization."""
    state = final_state(primitive, phases)
    p = np.abs(state)**2
    leakage = p[..., 2:].sum(axis=-1) if p.shape[-1] > 2 else np.zeros(p.shape[:-1])
    return p[..., 0], p[..., 1], leakage
