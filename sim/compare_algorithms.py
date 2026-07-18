#!/usr/bin/env python3
"""
compare_algorithms.py
Benchmark RCB against SCB, LSMI, Subspace-ESB, and DAS.

Algorithms:
  - DAS:  Delay-and-Sum (uniform beamformer), non-adaptive baseline
  - SCB:  Standard Capon (fragile to steering vector mismatch)
  - LSMI: Diagonally Loaded SMI (β/σ²_n swept for best-case performance)
  - ESB:  Eigenspace projection (signal+interference subspace known)
  - RCB:  Robust Capon (Lagrange multiplier solver, ε=1.5ε₀)

Output: results/comparison/comparison_fig*.png
"""

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

# =============================================================================
# Constants (same as simulation config)
# =============================================================================
M = 10
d_over_lambda = 0.5
theta_soi = 10
soi_power_dB = 20
intf_power_dB = 40
noise_power_dB = 0
all_intf_DOAs = np.array([-75, -60, -45, -30, -10, 25, 35, 50])

OUT_DIR = 'results/comparison'

# =============================================================================
# Core helper functions
# =============================================================================
def steering_vector(theta_deg, M, d_over_lambda=0.5):
    return np.exp(-1j * 2 * np.pi * d_over_lambda
                  * np.sin(np.deg2rad(theta_deg))
                  * np.arange(M))


def db2pow(x): return 10.0 ** (x / 10.0)
def pow2db(x): return 10.0 * np.log10(np.maximum(x, 1e-30))


def generate_covariance(M, d_over_lambda, theta_soi, soi_power_dB,
                        theta_intf, intf_power_dB, noise_power_dB):
    sigma2_soi = db2pow(soi_power_dB)
    sigma2_intf = db2pow(intf_power_dB)
    sigma2_noise = db2pow(noise_power_dB)

    a0 = steering_vector(theta_soi, M, d_over_lambda)
    R = sigma2_soi * np.outer(a0, a0.conj())
    for th in np.atleast_1d(theta_intf):
        ak = steering_vector(th, M, d_over_lambda)
        R = R + sigma2_intf * np.outer(ak, ak.conj())
    R += sigma2_noise * np.eye(M)
    return R


# =============================================================================
# Algorithm implementations
# =============================================================================

def das_power(R, a):
    """Delay-and-Sum (uniform beamformer)."""
    w = a / M
    return np.real(w.conj() @ R @ w)


def scb_power(R, a):
    """Standard Capon."""
    R_inv_a = np.linalg.solve(R, a)
    return 1.0 / np.real(a.conj() @ R_inv_a)


def lsmi_power(R, a, beta):
    """Loaded SMI Capon spectrum."""
    R_loaded = R + beta * np.eye(M)
    R_inv_a = np.linalg.solve(R_loaded, a)
    return 1.0 / np.real(a.conj() @ R_inv_a)


def lsmi_find_best_beta(R, a, true_power_linear):
    """Sweep β and return the LSMI power estimate closest to true_power."""
    eigvals = np.sort(np.linalg.eigvalsh(R))
    sigma_n = np.maximum(eigvals[0], 1e-10)  # noise floor estimate

    # Sweep β in log scale from 0.01× to 100× noise floor
    betas = np.logspace(-2, 2, 60) * sigma_n
    best_err = np.inf
    best_power = 0.0
    for beta in betas:
        p = lsmi_power(R, a, beta)
        err = abs(p - true_power_linear)
        if err < best_err:
            best_err = err
            best_power = p
    return best_power, betas


def esb_power(R, a, n_signal):
    """Eigenspace projection (ESB)."""
    d, V = np.linalg.eigh(R)
    # Signal+interference subspace (last n_signal eigenvectors)
    Vs = V[:, -n_signal:]
    # Project a onto signal subspace
    a_proj = Vs @ (Vs.conj().T @ a)
    # Normalize to ||a||² = M
    a_proj_norm = np.sqrt(M) * a_proj / np.linalg.norm(a_proj)
    # SCB with projected steering vector
    return scb_power(R, a_proj_norm)


def rcb_power(R, a_bar, epsilon, M, return_extra=False):
    """RCB via Lagrange multiplier (wrapper around existing code)."""
    if epsilon <= 0:
        return scb_power(R, a_bar), None, None, a_bar

    d, V = np.linalg.eigh(R)
    z = V.conj().T @ a_bar
    z_abs2 = np.abs(z) ** 2

    def g(mu):
        return np.sum(z_abs2 * (mu / (d + mu)) ** 2)

    mu_high = 1.0
    while g(mu_high) < epsilon and mu_high < 1e15:
        mu_high *= 2
    mu_low, tol = 0.0, 1e-10
    for _ in range(1000):
        mu_mid = (mu_low + mu_high) / 2
        g_mid = g(mu_mid)
        if abs(g_mid - epsilon) < tol:
            break
        if g_mid < epsilon:
            mu_low = mu_mid
        else:
            mu_high = mu_mid
    mu_opt = (mu_low + mu_high) / 2
    x = z * d / (d + mu_opt)
    a_raw = V @ x
    sigma2_tilde = 1.0 / np.real(np.sum(np.abs(x) ** 2 / d))

    # Scaling correction: normalize to ||a||² = M
    norm_a = np.linalg.norm(a_raw)
    a_hat = np.sqrt(M) * a_raw / norm_a
    sigma2_hat = sigma2_tilde * norm_a ** 2 / M

    if return_extra:
        return sigma2_hat, mu_opt, epsilon, a_hat
    return sigma2_hat, None, None, a_hat


# =============================================================================
# Figure 1: Power vs ε/ε₀ for all methods at K=1,3,8
# =============================================================================
def fig_power_vs_epsilon():
    print("Figure A: Power vs epsilon/epsilon0 ...")
    delta = 0.2
    a_true = steering_vector(theta_soi, M)
    a_bar = steering_vector(theta_soi + delta, M)
    eps0 = np.linalg.norm(a_true - a_bar) ** 2

    K_list = [1, 3, 8]
    eps_factors = np.arange(0.1, 3.01, 0.1)
    true_power_dB = soi_power_dB
    true_power_lin = db2pow(true_power_dB)

    # Colors: DAS=gray, SCB=blue, LSMI=red-orange (thick), ESB=purple, RCB=green
    colors = {
        'DAS': '#888888',
        'SCB': '#1f77b4',
        'LSMI': '#d62728',
        'ESB': '#9467bd',
        'RCB': '#2ca02c',
    }
    styles = {'DAS': ':', 'SCB': '--', 'LSMI': '-', 'ESB': (0, (3, 1, 1, 1)), 'RCB': '-'}

    fig, axes = plt.subplots(1, 3, figsize=(14, 4.5), sharey=True)

    for ki, K in enumerate(K_list):
        ax = axes[ki]
        R = generate_covariance(M, d_over_lambda, theta_soi, soi_power_dB,
                                all_intf_DOAs[:K], intf_power_dB, noise_power_dB)

        eps_vec = eps_factors * eps0
        results = {k: [] for k in colors}

        for eps in eps_vec:
            # DAS (constant)
            r_das = das_power(R, a_bar)
            results['DAS'].append(r_das)

            # SCB
            results['SCB'].append(scb_power(R, a_bar))

            # LSMI optimal β
            r_lsmi, betas_used = lsmi_find_best_beta(R, a_bar, true_power_lin)
            results['LSMI'].append(r_lsmi)

            # ESB (D = K+1)
            r_esb = esb_power(R, a_bar, K + 1)
            results['ESB'].append(r_esb)

            # RCB
            r_rcb, _, _, _ = rcb_power(R, a_bar, eps, M)
            results['RCB'].append(r_rcb)

        for name in colors:
            vals_db = pow2db(np.array(results[name]))
            lw = 2.5 if name == 'LSMI' else 1.5
            ax.plot(eps_factors, vals_db, color=colors[name],
                    linestyle=styles[name], linewidth=lw,
                    label=name, alpha=0.85)

        ax.axhline(true_power_dB, color='black', linestyle='-',
                   linewidth=1.0, alpha=0.7)
        ax.text(2.5, true_power_dB + 0.15, 'True',
                fontsize=8, color='black', ha='right')

        ax.set_xlabel(r'$\epsilon / \epsilon_0$', fontsize=11)
        ax.set_title(f'K = {K}', fontsize=12)
        ax.grid(True, alpha=0.3)
        if ki == 0:
            ax.set_ylabel('Estimated SOI Power (dB)', fontsize=11)
        ax.set_ylim([10, 35])

    handles = [plt.Line2D([0], [0], color=colors[n], linestyle=styles[n],
                          linewidth=1.5, label=n) for n in ['DAS', 'SCB', 'LSMI', 'ESB', 'RCB']]
    fig.legend(handles=handles, loc='lower center', ncol=5, fontsize=10,
               bbox_to_anchor=(0.5, -0.08))
    fig.suptitle(r'Algorithm comparison: power estimate vs $\epsilon/\epsilon_0$ ($\Delta=0.2^\circ$)',
                 fontsize=13, y=1.02)
    plt.tight_layout()
    plt.savefig(f'{OUT_DIR}/comparison_fig1_power_vs_epsilon.png',
                dpi=200, bbox_inches='tight')
    plt.close()
    print("  Saved: comparison_fig1_power_vs_epsilon.png")


# =============================================================================
# Figure 2: Power vs mismatch angle Δ
# =============================================================================
def fig_power_vs_delta():
    print("Figure B: Power vs mismatch angle ...")
    deltas = np.array([0.0, 0.01, 0.05, 0.1, 0.15, 0.2, 0.3,
                       0.5, 0.75, 1.0, 1.5])
    K_demo = 3
    true_power_dB = soi_power_dB
    true_power_lin = db2pow(true_power_dB)

    R = generate_covariance(M, d_over_lambda, theta_soi, soi_power_dB,
                            all_intf_DOAs[:K_demo], intf_power_dB, noise_power_dB)

    results = {k: [] for k in ['DAS', 'SCB', 'LSMI', 'ESB', 'RCB']}

    for delta in deltas:
        a_bar = steering_vector(theta_soi + delta, M)
        a_true = steering_vector(theta_soi, M)
        eps0 = np.linalg.norm(a_true - a_bar) ** 2

        results['DAS'].append(das_power(R, a_bar))
        results['SCB'].append(scb_power(R, a_bar))
        best_lsmi, _ = lsmi_find_best_beta(R, a_bar, true_power_lin)
        results['LSMI'].append(best_lsmi)
        results['ESB'].append(esb_power(R, a_bar, K_demo + 1))

        # RCB: use ε = 1.5×ε₀ (but clamp at minimum if delta≈0)
        eps_rcb = max(1.5 * eps0, 1e-4)
        rcb_val, _, _, _ = rcb_power(R, a_bar, eps_rcb, M)
        results['RCB'].append(rcb_val)

    colors = {'DAS': '#888888', 'SCB': '#1f77b4', 'LSMI': '#ff7f0e',
              'ESB': '#9467bd', 'RCB': '#2ca02c'}
    styles = {'DAS': ':', 'SCB': '--', 'LSMI': '-.', 'ESB': (0, (3, 1, 1, 1)), 'RCB': '-'}

    fig, ax = plt.subplots(figsize=(8, 5))

    for name in colors:
        vals_db = pow2db(np.array(results[name]))
        ax.plot(deltas, vals_db, color=colors[name], linestyle=styles[name],
                linewidth=1.8, label=name, marker='o', markersize=4)

    ax.axhline(true_power_dB, color='black', linestyle='-', linewidth=1.2,
               alpha=0.7, label=f'True power = {true_power_dB} dB')

    # Annotation for the key "反直觉" region
    ax.annotate('SCB drops fast\nwith mismatch',
                xy=(0.3, pow2db(results['SCB'][5])),
                xytext=(0.6, 28),
                fontsize=9, color=colors['SCB'],
                arrowprops=dict(arrowstyle='->', color=colors['SCB'], alpha=0.6))
    ax.annotate('LSMI/ESB/RCB robust\nacross all Δ',
                xy=(1.0, pow2db(results['RCB'][-3])),
                xytext=(0.7, 22.5),
                fontsize=9, color='green',
                arrowprops=dict(arrowstyle='->', color='green', alpha=0.6))

    ax.set_xlabel(r'Mismatch angle $\Delta$ (degrees)', fontsize=12)
    ax.set_ylabel('Estimated SOI Power (dB)', fontsize=12)
    ax.set_title(r'Power estimate vs $\Delta$ (K={})'.format(K_demo), fontsize=13)
    ax.grid(True, alpha=0.3)
    ax.set_xlim([0, 1.5])
    ax.legend(loc='lower right', fontsize=9, ncol=2)

    plt.tight_layout()
    plt.savefig(f'{OUT_DIR}/comparison_fig2_power_vs_delta.png',
                dpi=200, bbox_inches='tight')
    plt.close()
    print("  Saved: comparison_fig2_power_vs_delta.png")


# =============================================================================
# Figure 3: Beam pattern comparison
# =============================================================================
def fig_beam_pattern():
    print("Figure C: Beam pattern comparison ...")
    delta = 0.2
    K = 3
    eps_factor = 2.0

    R = generate_covariance(M, d_over_lambda, theta_soi, soi_power_dB,
                            all_intf_DOAs[:K], intf_power_dB, noise_power_dB)
    a_bar = steering_vector(theta_soi + delta, M)
    a_true = steering_vector(theta_soi, M)
    eps0 = np.linalg.norm(a_true - a_bar) ** 2

    # Beamformer weights for each method
    def get_weights(method):
        if method == 'DAS':
            return a_bar / M
        elif method == 'SCB':
            w = np.linalg.solve(R, a_bar)
            return w / (a_bar.conj() @ w)
        elif method == 'LSMI':
            beta = 10.0 * np.sort(np.linalg.eigvalsh(R))[0]
            R_loaded = R + beta * np.eye(M)
            w = np.linalg.solve(R_loaded, a_bar)
            return w / (a_bar.conj() @ w)
        elif method == 'ESB':
            a_proj_hat = esb_steering(R, a_bar, K + 1)
            w = np.linalg.solve(R, a_proj_hat)
            return w / (a_proj_hat.conj() @ w)
        elif method == 'RCB':
            _, _, _, a_hat = rcb_power(R, a_bar, eps_factor * eps0, M,
                                        return_extra=True)
            w = np.linalg.solve(R, a_hat)
            return w / (a_hat.conj() @ w)

    def esb_steering(R, a, n_signal):
        d, V = np.linalg.eigh(R)
        Vs = V[:, -n_signal:]
        a_proj = Vs @ (Vs.conj().T @ a)
        return np.sqrt(M) * a_proj / np.linalg.norm(a_proj)

    colors = {'DAS': '#888888', 'SCB': '#1f77b4', 'LSMI': '#ff7f0e',
              'ESB': '#9467bd', 'RCB': '#2ca02c'}
    styles = {'DAS': ':', 'SCB': '--', 'LSMI': '-.', 'ESB': (0, (3, 1, 1, 1)), 'RCB': '-'}

    theta_scan = np.linspace(-90, 90, 361)
    fig, ax = plt.subplots(figsize=(9, 5))

    for name in colors:
        w = get_weights(name)
        pattern = np.array([np.abs(w.conj() @ steering_vector(th, M)) ** 2
                            for th in theta_scan])
        pattern_dB = 10 * np.log10(np.maximum(pattern / pattern.max(), 1e-10))
        ax.plot(theta_scan, pattern_dB, color=colors[name],
                linestyle=styles[name], linewidth=1.5, label=name)

    # Mark SOI and interference directions
    ax.axvline(theta_soi, color='black', linestyle='-', linewidth=1.2,
               alpha=0.5, label=f'SOI ({theta_soi}°)')
    for k, th in enumerate(all_intf_DOAs[:K]):
        ax.axvline(th, color='gray', linestyle=':', linewidth=1.0,
                   alpha=0.5)

    ax.set_xlabel('Angle (degrees)', fontsize=12)
    ax.set_ylabel('Beam Pattern (dB)', fontsize=12)
    ax.set_title(f'Beam pattern comparison (K={K}, $\Delta={delta}^\circ$, $\epsilon={eps_factor}\\epsilon_0$)',
                 fontsize=13)
    ax.legend(loc='lower left', fontsize=8, ncol=2)
    ax.grid(True, alpha=0.3)
    ax.set_xlim([-90, 90])
    ax.set_ylim([-60, 5])

    plt.tight_layout()
    plt.savefig(f'{OUT_DIR}/comparison_fig3_beam_pattern.png',
                dpi=200, bbox_inches='tight')
    plt.close()
    print("  Saved: comparison_fig3_beam_pattern.png")


# =============================================================================
# Figure 4: Summary bar chart + table for K=1,3,8
# =============================================================================
def fig_summary():
    print("Figure D: Summary bar chart ...")
    delta = 0.2
    eps_factor = 1.5  # RCB at 1.5 ε₀
    K_rep = [1, 3, 8]
    true_power_dB = soi_power_dB
    true_power_lin = db2pow(true_power_dB)

    a_true = steering_vector(theta_soi, M)
    a_bar = steering_vector(theta_soi + delta, M)
    eps0 = np.linalg.norm(a_true - a_bar) ** 2

    methods = ['DAS', 'SCB', 'LSMI', 'ESB', 'RCB']
    method_color = ['#888888', '#1f77b4', '#ff7f0e', '#9467bd', '#2ca02c']
    results = {K: {} for K in K_rep}

    for K in K_rep:
        R = generate_covariance(M, d_over_lambda, theta_soi, soi_power_dB,
                                all_intf_DOAs[:K], intf_power_dB, noise_power_dB)

        results[K]['DAS'] = das_power(R, a_bar)
        results[K]['SCB'] = scb_power(R, a_bar)
        best_lsmi, _ = lsmi_find_best_beta(R, a_bar, true_power_lin)
        results[K]['LSMI'] = best_lsmi
        results[K]['ESB'] = esb_power(R, a_bar, K + 1)
        rcb_val, _, _, _ = rcb_power(R, a_bar, eps_factor * eps0, M)
        results[K]['RCB'] = rcb_val

    fig, ax = plt.subplots(figsize=(8, 5))
    x = np.arange(len(K_rep))
    width = 0.15
    offsets = np.linspace(-2 * width, 2 * width, len(methods))

    for mi, method in enumerate(methods):
        vals_db = [pow2db(results[K][method]) for K in K_rep]
        bars = ax.bar(x + offsets[mi], vals_db, width,
                      color=method_color[mi], label=method, alpha=0.85)
        for vi, (v, b) in enumerate(zip(vals_db, bars)):
            label = f'{v:.1f}' if method != 'DAS' else f'{v:.0f}'
            ax.text(b.get_x() + b.get_width() / 2, b.get_height() + 0.2,
                    label, ha='center', va='bottom', fontsize=7, rotation=45,
                    color=method_color[mi])

    ax.axhline(true_power_dB, color='black', linestyle='-', linewidth=1.2,
               alpha=0.7)
    ax.text(2.2, true_power_dB + 0.3, f'True = {true_power_dB} dB',
            fontsize=9, color='black')

    ax.set_ylabel('Estimated SOI Power (dB)', fontsize=12)
    ax.set_title(f'Algorithm comparison summary ($\Delta={delta}^\circ$, RCB $\epsilon={eps_factor}\epsilon_0$)',
                 fontsize=13)
    ax.set_xticks(x)
    ax.set_xticklabels([f'K={k}' for k in K_rep])
    ax.legend(loc='upper right', fontsize=9)
    ax.grid(True, alpha=0.3, axis='y')
    ax.set_ylim([15, 55])

    plt.tight_layout()
    plt.savefig(f'{OUT_DIR}/comparison_fig4_summary_bar.png',
                dpi=200, bbox_inches='tight')
    plt.close()
    print("  Saved: comparison_fig4_summary_bar.png")

    # Print table
    print(f"\n  Summary table (Δ={delta}°, ε={eps_factor}ε₀):")
    print(f"  {'Method':<8} {'K=1':>10} {'K=3':>10} {'K=8':>10}")
    print(f"  {'-'*30}")
    for method in methods:
        vals = [pow2db(results[K][method]) for K in K_rep]
        vals_str = [f'{v:.2f} dB' for v in vals]
        print(f"  {method:<8} {vals_str[0]:>10} {vals_str[1]:>10} {vals_str[2]:>10}")
    print(f"  {'True':<8} {'20.00 dB':>10} {'20.00 dB':>10} {'20.00 dB':>10}")
    print(f"  {'-'*30}")


# =============================================================================
# Figure 5: LSMI sensitivity to β
# =============================================================================
def fig_lsmi_sensitivity():
    print("Figure E: LSMI sensitivity to beta ...")
    delta = 0.2
    K = 3
    eps_factor = 1.5
    true_power_lin = db2pow(soi_power_dB)

    R = generate_covariance(M, d_over_lambda, theta_soi, soi_power_dB,
                            all_intf_DOAs[:K], intf_power_dB, noise_power_dB)
    a_bar = steering_vector(theta_soi + delta, M)
    a_true = steering_vector(theta_soi, M)
    eps0 = np.linalg.norm(a_true - a_bar) ** 2

    eigvals = np.sort(np.linalg.eigvalsh(R))
    sigma_n = np.maximum(eigvals[0], 1e-10)
    betas = np.logspace(-3, 3, 100) * sigma_n

    lsmi_curve = np.array([pow2db(lsmi_power(R, a_bar, beta)) for beta in betas])

    # RCB estimate (Reference, ε/ε₀ = 0.1, 0.5, 1.0, 2.0)
    rcb_eps_vals = [0.1, 0.5, 1.0, 1.5, 2.0]
    rcb_results = []
    for ef in rcb_eps_vals:
        rcb, _, _, _ = rcb_power(R, a_bar, ef * eps0, M)
        rcb_results.append(pow2db(rcb))

    fig, ax = plt.subplots(figsize=(8, 4.5))
    ax.semilogx(betas / sigma_n, lsmi_curve, 'b-', linewidth=2.0, label='LSMI')

    # RCB horizontal reference lines
    for ef, rv in zip(rcb_eps_vals, rcb_results):
        ax.axhline(rv, color='green', linestyle=':', linewidth=1.0,
                   alpha=0.6)
        ax.text(100, rv + 0.3, f'RCB ($\\epsilon={ef}\\epsilon_0$) = {rv:.2f}',
                fontsize=8, color='green', va='bottom')

    ax.axhline(soi_power_dB, color='black', linestyle='-', linewidth=1.5,
               label=f'True = {soi_power_dB} dB', alpha=0.7)

    # Mark the optimal β region
    best_idx = np.argmin(np.abs(lsmi_curve - soi_power_dB))
    best_beta = betas[best_idx]
    ax.plot(best_beta / sigma_n, lsmi_curve[best_idx], 'ro', markersize=10,
            markeredgecolor='black', markeredgewidth=1.5, zorder=5)
    ax.annotate(f'Optimal $\\beta = {best_beta/sigma_n:.2f}\\sigma_n^2$',
                xy=(best_beta / sigma_n, lsmi_curve[best_idx]),
                xytext=(best_beta / sigma_n * 0.5, lsmi_curve[best_idx] - 4),
                fontsize=9, color='red',
                arrowprops=dict(arrowstyle='->', color='red'))

    # Shade the practical β range
    ax.axvspan(0.1, 10, color='gray', alpha=0.07, label='Practical β range [0.1σ², 10σ²]')

    ax.set_xlabel(r'Diagonal loading factor $\beta / \sigma_n^2$', fontsize=11)
    ax.set_ylabel('Estimated SOI Power (dB)', fontsize=11)
    ax.set_title(rf'LSMI sensitivity to $\beta$ (K={K}, $\Delta={delta}^\circ$) + RCB reference',
                 fontsize=12)
    ax.legend(loc='lower right', fontsize=9)
    ax.grid(True, alpha=0.3, which='both')
    ax.set_ylim([14, 25])

    # Annotation explaining the gap
    ax.annotate('RCB gives stable estimate\nacross wide ε range',
                xy=(1e2, 20.6), xytext=(1e0, 18),
                fontsize=9, color='green', ha='center',
                arrowprops=dict(arrowstyle='->', color='green', alpha=0.6))

    plt.tight_layout()
    plt.savefig(f'{OUT_DIR}/comparison_fig5_lsmi_sensitivity.png',
                dpi=200, bbox_inches='tight')
    plt.close()
    print("  Saved: comparison_fig5_lsmi_sensitivity.png")


# =============================================================================
# Main
# =============================================================================
if __name__ == '__main__':
    import os
    os.makedirs(OUT_DIR, exist_ok=True)

    fig_power_vs_epsilon()
    fig_power_vs_delta()
    fig_beam_pattern()
    fig_summary()
    fig_lsmi_sensitivity()

    print("\nAll 5 comparison figures generated successfully!")
