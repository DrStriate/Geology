import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import least_squares

# Sample data from RotationRateRegression.py
t_data = np.array([16.3, 16.3, 16.3, 45.0, 44.5, 49.0], dtype=float)
R_data = np.array([15.6, 25.0, 23.5, 53.0, 45.3, 67.4], dtype=float)
av_data = R_data / t_data

w_0 = 0.6


def w_bar(t, dw, tau, p):
  t_arr = np.asarray(t, dtype=float)
  u = np.maximum(t_arr, 0.0) / tau
  return w_0 + dw * (1.0 - np.exp(-(u**p)))


def R_total(t, dw, tau, p):
  t_arr = np.asarray(t, dtype=float)
  return t_arr * w_bar(t_arr, dw, tau, p)


def w_inst(t, dw, tau, p):
  t_arr = np.asarray(t, dtype=float)
  u = np.maximum(t_arr, 0.0) / tau
  exp_term = np.exp(-(u**p))
  wb = w_0 + dw * (1.0 - exp_term)
  return wb + dw * p * (u**p) * exp_term


# 1. Example: chosen shape (tau=6.0, p=2.0) with dw solved so w_bar(15.0) = 1.19
tau_ex, p_ex = 6.0, 2.0
dw_ex = (1.19 - w_0) / (1.0 - np.exp(-((15.0 / tau_ex) ** p_ex)))

# 2. Fitted: unconstrained least-squares fit to sample R_i / t_i
res = least_squares(
  lambda params: w_bar(t_data, params[0], params[1], params[2]) - av_data,
  x0=[0.65, 8.0, 2.0],
  bounds=([0.0, 0.5, 1.0], [3.0, 40.0, 5.0]),
)
dw_fit, tau_fit, p_fit = res.x

t_grid = np.linspace(0.0, 50.0, 501)

fig, axes = plt.subplots(1, 2, figsize=(11, 4.3), dpi=150)

# Left: Average rate R(t) / t
axes[0].plot(
  t_grid,
  w_bar(t_grid, dw_ex, tau_ex, p_ex),
  lw=2,
  color="#1f77b4",
  label=f"Example (w_asym={w_0 + dw_ex:.2f}, tau={tau_ex:.0f}, p={p_ex:.0f})",
)
axes[0].plot(
  t_grid,
  w_bar(t_grid, dw_fit, tau_fit, p_fit),
  lw=2,
  linestyle="--",
  color="#ff7f0e",
  label=f"Fitted (w_asym={w_0 + dw_fit:.2f}, tau={tau_fit:.1f}, p={p_fit:.1f})",
)
axes[0].scatter(t_data, av_data, color="#ff7f0e", zorder=5, label="Sample R_i / t_i")
axes[0].axhline(1.19, color="gray", linestyle=":", lw=1.1, label="1.19 °/Ma reference")
axes[0].axvspan(15.0, 50.0, color="gray", alpha=0.08, label="15–50 Ma window")
axes[0].set_title("Average Rate  R(t) / t")
axes[0].set_xlabel("Age t (Ma)")
axes[0].set_ylabel("Average Rate (°/Ma)")
axes[0].set_xlim(0.0, 50.0)
axes[0].set_ylim(0.5, 1.85)
axes[0].grid(True, alpha=0.3)
axes[0].legend(fontsize=7.5, loc="lower right")

# Right: Implied instantaneous rate w(t) = dR/dt
axes[1].plot(
  t_grid,
  w_inst(t_grid, dw_ex, tau_ex, p_ex),
  lw=2,
  color="#1f77b4",
  label="Example implied w(t)",
)
axes[1].plot(
  t_grid,
  w_inst(t_grid, dw_fit, tau_fit, p_fit),
  lw=2,
  linestyle="--",
  color="#ff7f0e",
  label="Fitted implied w(t)",
)
axes[1].axhline(1.19, color="gray", linestyle=":", lw=1.1, label="1.19 °/Ma reference")
axes[1].axvspan(15.0, 50.0, color="gray", alpha=0.08, label="15–50 Ma window")
axes[1].set_title("Implied Instantaneous Rate  w(t) = dR/dt")
axes[1].set_xlabel("Age t (Ma)")
axes[1].set_ylabel("Instantaneous Rate (°/Ma)")
axes[1].set_xlim(0.0, 50.0)
axes[1].set_ylim(0.5, 1.85)
axes[1].grid(True, alpha=0.3)
axes[1].legend(fontsize=7.5, loc="lower right")

plt.tight_layout()
plt.show()