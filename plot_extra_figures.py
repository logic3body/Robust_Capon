#!/usr/bin/env python3
"""
plot_extra_figures.py
Generate 5 additional figures for the Robust Capon Beamforming analysis.

Figures:
  new_fig1:  g(μ) curve + solution (algorithm core, monotonicity)
  new_fig2:  |R| heatmap + eigenvalue spectrum (input structure)
  new_fig3:  SCB vs RCB degradation vs mismatch angle Δ (反直觉)
  new_fig4:  ||â - a_true||² vs ε (steering vector convergence)
  new_fig5:  RCB error heatmap over (ε, Δ) (parameter robustness)
"""

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

# =============================================================================
# Core algorithm (same as scripts/plot_paper_figures.py)
# =============================================================================

def steering_vector(theta_deg, M, d_over_lambda=0.5):
    theta_rad = np.deg2rad(theta_deg)
    n = np.arange(M)
    return np.exp(-1j * 2 * np.pi * d_over_lambda * np.sin(theta_rad) * n)


def db2pow(x): return 10 ** (x / 10)
def pow2db(x): return 10 * np.log10(np.maximum(x, 1e-20))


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
    R = R + sigma2_noise * np.eye(M)
    return R


def scb_power(R, a0):
    R_inv_a0 = np.linalg.solve(R, a0)
    sigma2_hat = 1.0 / np.real(a0.conj() @ R_inv_a0)
    return sigma2_hat


def scaling_correction(a_hat_raw, sigma2_tilde, M):
    norm_a = np.linalg.norm(a_hat_raw)
    a_hat_normalized = np.sqrt(M) * a_hat_raw / norm_a
    sigma2_hat = sigma2_tilde * norm_a**2 / M
    return a_hat_normalized, sigma2_hat


def rcb_lagrange(R, a_bar, epsilon, M, return_a_raw=False):
    if epsilon == 0:
        sigma2_tilde = 1.0 / np.real(a_bar.conj() @ np.linalg.solve(R, a_bar))
        a_hat, sigma2_hat = scaling_correction(a_bar, sigma2_tilde, M)
        return a_hat, sigma2_tilde, 0.0, a_bar

    d, V = np.linalg.eigh(R)
    z = V.conj().T @ a_bar
    z_abs2 = np.abs(z)**2

    def g(mu):
        return np.sum(z_abs2 * (mu / (d + mu))**2)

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
    sigma2_tilde = 1.0 / np.real(np.sum(np.abs(x)**2 / d))
    a_hat, sigma2_hat = scaling_correction(a_raw, sigma2_tilde, M)
    return a_hat, sigma2_tilde, mu_opt, a_raw


# =============================================================================
# Simulation parameters
# =============================================================================

M = 10
d_over_lambda = 0.5
theta_soi = 10
soi_power_dB = 20
intf_power_dB = 40
noise_power_dB = 0
all_intf_DOAs = np.array([-75, -60, -45, -30, -10, 25, 35, 50])

OUT_DIR = 'results/extra_figures'


# =============================================================================
# New Figure 1: g(μ) monotonicity + solution
# =============================================================================
def plot_g_function():
    print("Generating new Figure 1: g(mu) function...")

    K_demo = 3
    delta = 0.2
    R = generate_covariance(M, d_over_lambda, theta_soi, soi_power_dB,
                            all_intf_DOAs[:K_demo], intf_power_dB, noise_power_dB)
    a_bar = steering_vector(theta_soi + delta, M)
    a_true = steering_vector(theta_soi, M)
    epsilon0 = np.linalg.norm(a_true - a_bar)**2

    d, V = np.linalg.eigh(R)
    z = V.conj().T @ a_bar
    z_abs2 = np.abs(z)**2

    mu_grid = np.logspace(-4, 4, 2000)
    g_vals = np.array([np.sum(z_abs2 * (mu / (d + mu))**2) for mu in mu_grid])

    eps_ratios = [0.5, 1.0, 1.5, 2.0]
    eps_colors = plt.cm.viridis(np.linspace(0.2, 0.85, len(eps_ratios)))

    fig, axes = plt.subplots(1, 2, figsize=(13, 4.5))

    ax = axes[0]
    ax.plot(mu_grid, g_vals, 'k-', linewidth=2, label=r'$g(\mu)$')
    for r, c in zip(eps_ratios, eps_colors):
        eps = r * epsilon0
        _, _, mu_opt, _ = rcb_lagrange(R, a_bar, eps, M)
        # h_eps(mu) = g(mu) - eps
        h_vals = g_vals - eps
        ax.plot(mu_grid, h_vals, color=c, linewidth=1.4, linestyle='-',
                label=rf'$\epsilon = {r}\epsilon_0$')
        ax.plot(mu_opt, 0, 'o', color=c, markersize=10, markeredgecolor='black',
                markeredgewidth=0.8, zorder=5)
        ax.annotate(rf'$\mu^*={mu_opt:.2f}$',
                    xy=(mu_opt, 0), xytext=(8, 8),
                    textcoords='offset points', fontsize=8, color=c)

    ax.axhline(0, color='black', linestyle=':', linewidth=1.2)
    ax.set_xscale('log')
    ax.set_xlabel(r'$\mu$ (log scale)', fontsize=12)
    ax.set_ylabel(r'$g(\mu) - \epsilon$', fontsize=12)
    ax.set_title(rf'Solving $g(\mu) = \epsilon$ (root finding, K={K_demo}, $\Delta={delta}^\circ$)',
                 fontsize=12)
    ax.set_xlim([1e-2, 1e3])
    y_lo = g_vals[0] - 2.0 * epsilon0
    y_hi = 0.05
    ax.set_ylim([y_lo, y_hi])
    ax.legend(loc='upper right', fontsize=8, ncol=2)
    ax.grid(True, alpha=0.3, which='both')

    # Right subplot: solutions across K
    ax2 = axes[1]
    K_list = [1, 2, 3, 5, 8]
    cmap_K = plt.cm.plasma(np.linspace(0.1, 0.9, len(K_list)))
    eps_range = np.linspace(0.01 * epsilon0, 3.0 * epsilon0, 200)
    for K, c in zip(K_list, cmap_K):
        R_K = generate_covariance(M, d_over_lambda, theta_soi, soi_power_dB,
                                   all_intf_DOAs[:K], intf_power_dB, noise_power_dB)
        d_K, V_K = np.linalg.eigh(R_K)
        z_K = V_K.conj().T @ a_bar
        z_abs2_K = np.abs(z_K)**2
        mu_opts = []
        for eps in eps_range:
            mu_high = 1.0
            while np.sum(z_abs2_K * (mu_high / (d_K + mu_high))**2) < eps and mu_high < 1e15:
                mu_high *= 2
            mu_low = 0.0
            for _ in range(80):
                mu_mid = (mu_low + mu_high) / 2
                g_mid = np.sum(z_abs2_K * (mu_mid / (d_K + mu_mid))**2)
                if g_mid < eps:
                    mu_low = mu_mid
                else:
                    mu_high = mu_mid
            mu_opts.append((mu_low + mu_high) / 2)
        ax2.plot(eps_range / epsilon0, mu_opts, color=c, linewidth=1.5, label=f'K = {K}')

    ax2.set_xscale('log')
    ax2.set_yscale('log')
    ax2.set_xlabel(r'$\epsilon / \epsilon_0$', fontsize=12)
    ax2.set_ylabel(r'$\mu^*$ (log scale)', fontsize=12)
    ax2.set_title(r'Optimal multiplier $\mu^*$ vs $\epsilon$', fontsize=12)
    ax2.legend(loc='lower right', fontsize=9)
    ax2.grid(True, alpha=0.3, which='both')

    fig.suptitle('Algorithm core: one-dimensional root finding in eigenspace',
                 fontsize=14, y=1.02)
    plt.tight_layout()
    plt.savefig(f'{OUT_DIR}/new_fig1_g_function.png', dpi=200, bbox_inches='tight')
    plt.close()
    print(f"  Saved: {OUT_DIR}/new_fig1_g_function.png")


# =============================================================================
# New Figure 2: |R| heatmap + eigenvalue spectrum
# =============================================================================
def plot_covariance_structure():
    print("Generating new Figure 2: covariance structure...")

    K_demo = 3
    R = generate_covariance(M, d_over_lambda, theta_soi, soi_power_dB,
                            all_intf_DOAs[:K_demo], intf_power_dB, noise_power_dB)
    eigvals = np.sort(np.linalg.eigvalsh(R))[::-1]
    eigvals_dB = 10 * np.log10(np.maximum(eigvals, 1e-10))

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))

    ax = axes[0]
    im = ax.imshow(np.log10(np.maximum(np.abs(R), 1.0)), cmap='viridis', aspect='auto')
    ax.set_title(r'$\log_{10}|\mathbf{R}|$  (K=3)', fontsize=12)
    ax.set_xlabel('Element index', fontsize=11)
    ax.set_ylabel('Element index', fontsize=11)
    plt.colorbar(im, ax=ax, fraction=0.046, pad=0.04, label=r'$\log_{10}|R_{ij}|$')
    ax.set_xticks(range(M))
    ax.set_yticks(range(M))

    ax = axes[1]
    markerline, stemlines, baseline = ax.stem(range(1, M+1), eigvals_dB, basefmt=' ')
    plt.setp(stemlines, color='steelblue', linewidth=1.5)
    plt.setp(markerline, color='steelblue', markersize=8)
    ax.axhline(noise_power_dB, color='red', linestyle='--', linewidth=1.2,
               label=f'Noise floor ({noise_power_dB} dB)')
    ax.set_xlabel('Eigenvalue index (descending)', fontsize=11)
    ax.set_ylabel('Power (dB)', fontsize=11)
    ax.set_title('Eigenvalue spectrum of R', fontsize=12)
    ax.set_xticks(range(1, M+1))
    ax.legend(loc='upper right', fontsize=9)
    ax.grid(True, alpha=0.3, axis='y')
    ax.set_ylim([-5, 60])

    # Annotate: K interference eigenvalues + 1 SOI + (M-K-1) noise
    ax.annotate(f'K={K_demo} interference\n(40 dB each)',
                xy=(K_demo, eigvals_dB[K_demo-1]),
                xytext=(K_demo+0.8, 48),
                fontsize=8, color='darkred',
                arrowprops=dict(arrowstyle='->', color='darkred', alpha=0.7))
    ax.annotate(f'SOI (20 dB)',
                xy=(K_demo+1, eigvals_dB[K_demo]),
                xytext=(K_demo+1.5, 22),
                fontsize=8, color='darkgreen',
                arrowprops=dict(arrowstyle='->', color='darkgreen', alpha=0.7))
    ax.annotate(f'M−K−1 = {M-K_demo-1} noise\neigenvalues',
                xy=(M, eigvals_dB[-1]),
                xytext=(M-3.5, 8),
                fontsize=8, color='gray',
                arrowprops=dict(arrowstyle='->', color='gray', alpha=0.7))

    fig.suptitle('Covariance structure: K+1 signal eigenvalues + (M−K−1) noise',
                 fontsize=14, y=1.03)
    plt.tight_layout()
    plt.savefig(f'{OUT_DIR}/new_fig2_covariance.png', dpi=200, bbox_inches='tight')
    plt.close()
    print(f"  Saved: {OUT_DIR}/new_fig2_covariance.png")


# =============================================================================
# New Figure 3: SCB vs RCB degradation vs Δ
# =============================================================================
def plot_scb_degradation_vs_delta():
    print("Generating new Figure 3: SCB vs RCB vs mismatch angle...")

    deltas = np.concatenate([np.array([0.01]), np.arange(0.05, 1.51, 0.05)])
    K_demo_list = [1, 3, 8]
    colors_K = {1: '#1f77b4', 3: '#ff7f0e', 8: '#2ca02c'}

    fig, ax = plt.subplots(figsize=(8, 5))

    for K in K_demo_list:
        R = generate_covariance(M, d_over_lambda, theta_soi, soi_power_dB,
                                all_intf_DOAs[:K], intf_power_dB, noise_power_dB)

        scb_curve = []
        rcb_curve = []
        for delta in deltas:
            a_bar = steering_vector(theta_soi + delta, M)
            a_true = steering_vector(theta_soi, M)
            epsilon0 = np.linalg.norm(a_true - a_bar)**2

            scb_curve.append(pow2db(np.real(scb_power(R, a_bar))))
            # RCB at ε = 1.5 ε₀ (recommended regime)
            eps_use = 1.5 * max(epsilon0, 1e-4)
            _, sigma2_tilde, _, a_raw = rcb_lagrange(R, a_bar, eps_use, M)
            sigma2_hat = sigma2_tilde * np.linalg.norm(a_raw)**2 / M
            rcb_curve.append(pow2db(np.real(sigma2_hat)))

        color = colors_K[K]
        ax.plot(deltas, scb_curve, '--', color=color, linewidth=1.6,
                label=f'SCB, K={K}', marker='o', markersize=4)
        ax.plot(deltas, rcb_curve, '-', color=color, linewidth=2.0,
                label=f'RCB ($\\epsilon=1.5\\epsilon_0$), K={K}', marker='s', markersize=4)

    ax.axhline(20, color='black', linestyle=':', linewidth=1.8, label='True power = 20 dB')
    ax.set_xlabel(r'Mismatch angle $\Delta$ (degrees)', fontsize=12)
    ax.set_ylabel('Estimated SOI Power (dB)', fontsize=12)
    ax.set_title(r'SCB vs RCB across mismatch angles $\Delta$', fontsize=13)
    ax.set_xlim([0, 1.5])
    ax.set_ylim([11, 22])
    ax.grid(True, alpha=0.3)
    ax.legend(loc='lower right', fontsize=8, ncol=2)

    # Vertical guide at Δ=0.2° to show K-dependent divergence
    ax.axvline(0.2, color='gray', linestyle=':', linewidth=1.0, alpha=0.5)

    # Annotate the counter-intuitive K-dependence at Δ=0.2°
    ax.annotate('Same Δ=0.2°:\n  K=1 → 17.1 dB\n  K=8 → 18.8 dB\n↓ more interferers → less degradation',
                xy=(0.2, 17.1), xytext=(0.55, 15.5),
                fontsize=9, color='red', ha='left',
                arrowprops=dict(arrowstyle='->', color='red', alpha=0.7))
    ax.annotate('RCB stable\nacross all Δ and K',
                xy=(1.0, 20.7), xytext=(0.55, 21.5),
                fontsize=9, color='green', ha='left',
                arrowprops=dict(arrowstyle='->', color='green', alpha=0.7))

    plt.tight_layout()
    plt.savefig(f'{OUT_DIR}/new_fig3_scb_degradation.png', dpi=200, bbox_inches='tight')
    plt.close()
    print(f"  Saved: {OUT_DIR}/new_fig3_scb_degradation.png")


# =============================================================================
# New Figure 4: ||â - a_true||² vs ε
# =============================================================================
def plot_steering_convergence():
    print("Generating new Figure 4: steering vector convergence...")

    K_demo_list = [1, 2, 3, 5, 8]
    delta = 0.2
    colors_K = plt.cm.viridis(np.linspace(0.1, 0.9, len(K_demo_list)))

    fig, axes = plt.subplots(1, 2, figsize=(13, 4.5))

    a_bar = steering_vector(theta_soi + delta, M)
    a_true = steering_vector(theta_soi, M)
    eps_at_true = np.linalg.norm(a_true - a_bar)**2

    eps_range = np.linspace(0.05, 3.0, 60) * eps_at_true
    eps_range = np.concatenate([np.array([0.0001]), eps_range])

    # Left: ||â - a_true||² / M vs ε/ε₀
    for K in K_demo_list:
        R = generate_covariance(M, d_over_lambda, theta_soi, soi_power_dB,
                                all_intf_DOAs[:K], intf_power_dB, noise_power_dB)
        norms = []
        for eps in eps_range:
            a_hat, _, _, _ = rcb_lagrange(R, a_bar, eps, M)
            norms.append(np.linalg.norm(a_hat - a_true)**2 / M)
        axes[0].plot(eps_range / eps_at_true, norms, '-', color=colors_K[K_demo_list.index(K)],
                     linewidth=1.5, label=f'K = {K}', marker='o', markersize=3)

    axes[0].axhline(eps_at_true / M, color='gray', linestyle=':', linewidth=1.0,
                    label=r'$\|\bar{\mathbf{a}} - \mathbf{a}_{\rm true}\|^2/M$ (no correction)')
    axes[0].set_xscale('log')
    axes[0].set_xlabel(r'$\epsilon / \epsilon_0$', fontsize=12)
    axes[0].set_ylabel(r'$\|\hat{\mathbf{a}} - \mathbf{a}_{\rm true}\|^2 \,/\, M$', fontsize=12)
    axes[0].set_title(r'Steering vector error vs $\epsilon$ ($\Delta=0.2^\circ$)', fontsize=12)
    axes[0].legend(loc='upper right', fontsize=8, ncol=2)
    axes[0].grid(True, alpha=0.3, which='both')

    # Right: DOA estimate from â as a function of ε
    K_for_doa = 3
    R = generate_covariance(M, d_over_lambda, theta_soi, soi_power_dB,
                            all_intf_DOAs[:K_for_doa], intf_power_dB, noise_power_dB)
    doas = []
    eps_fine = np.linspace(0.05, 3.0, 200) * eps_at_true
    for eps in eps_fine:
        a_hat, _, _, _ = rcb_lagrange(R, a_bar, eps, M)
        # DOA via MUSIC-like spectral search: angle with maximum projection
        theta_scan_fine = np.linspace(theta_soi - 5, theta_soi + delta + 5, 1001)
        projs = np.array([np.abs(np.conj(steering_vector(th, M)) @ a_hat) for th in theta_scan_fine])
        doas.append(theta_scan_fine[np.argmax(projs)])
    axes[1].plot(eps_fine / eps_at_true, doas, 'b-', linewidth=2.0)
    axes[1].axhline(theta_soi, color='red', linestyle='--', linewidth=1.5,
                    label=f'True DOA = {theta_soi}°')
    axes[1].axhline(theta_soi + delta, color='orange', linestyle=':', linewidth=1.5,
                    label=f'Presumed = {theta_soi+delta}°')
    axes[1].set_xscale('log')
    axes[1].set_xlabel(r'$\epsilon / \epsilon_0$', fontsize=12)
    axes[1].set_ylabel(r'Estimated DOA (degrees)', fontsize=12)
    axes[1].set_title(rf'DOA implied by $\hat{{\mathbf{{a}}}}$ (K={K_for_doa})', fontsize=12)
    axes[1].legend(loc='best', fontsize=9)
    axes[1].grid(True, alpha=0.3, which='both')
    axes[1].set_ylim([theta_soi - 0.5, theta_soi + delta + 0.5])

    fig.suptitle(r'How RCB corrects the steering vector: $\hat{\mathbf{a}}$ approaches $\mathbf{a}_{\rm true}$ for moderate $\epsilon$',
                 fontsize=13, y=1.04)
    plt.tight_layout()
    plt.savefig(f'{OUT_DIR}/new_fig4_steering_convergence.png', dpi=200, bbox_inches='tight')
    plt.close()
    print(f"  Saved: {OUT_DIR}/new_fig4_steering_convergence.png")


# =============================================================================
# New Figure 5: RCB error heatmap (ε, Δ)
# =============================================================================
def plot_rcb_heatmap():
    print("Generating new Figure 5: RCB parameter robustness heatmap...")

    K_demo = 3
    R = generate_covariance(M, d_over_lambda, theta_soi, soi_power_dB,
                            all_intf_DOAs[:K_demo], intf_power_dB, noise_power_dB)

    delta_grid = np.array([0.0, 0.05, 0.1, 0.2, 0.4, 0.6, 0.8, 1.0, 1.2, 1.5])
    eps_factors = np.arange(0.1, 3.01, 0.1)

    err_map_dB = np.zeros((len(delta_grid), len(eps_factors)))

    for i, delta in enumerate(delta_grid):
        a_bar = steering_vector(theta_soi + delta, M)
        a_true = steering_vector(theta_soi, M)
        epsilon0 = np.linalg.norm(a_true - a_bar)**2
        if epsilon0 < 1e-8:
            epsilon0 = 1e-8

        for j, factor in enumerate(eps_factors):
            eps = factor * epsilon0
            _, sigma2_tilde, _, a_raw = rcb_lagrange(R, a_bar, eps, M)
            sigma2_hat = sigma2_tilde * np.linalg.norm(a_raw)**2 / M
            err_map_dB[i, j] = pow2db(np.real(sigma2_hat))  # convert to dB

    fig, axes = plt.subplots(1, 2, figsize=(13, 5))

    # Left: RCB power estimate
    im = axes[0].imshow(err_map_dB, aspect='auto', origin='lower',
                        extent=[eps_factors[0], eps_factors[-1],
                                delta_grid[0], delta_grid[-1]],
                        cmap='viridis', vmin=18, vmax=22)
    cs = axes[0].contour(eps_factors, delta_grid, err_map_dB, levels=[19, 20, 21],
                         colors='white', linewidths=1.2, linestyles=['--', '-', '--'])
    axes[0].clabel(cs, fmt='%.0f dB', fontsize=8, inline=True)
    axes[0].set_xlabel(r'$\epsilon / \epsilon_0$', fontsize=12)
    axes[0].set_ylabel(r'Mismatch angle $\Delta$ (degrees)', fontsize=12)
    axes[0].set_title(f'RCB power estimate (dB), K={K_demo}', fontsize=12)
    plt.colorbar(im, ax=axes[0], fraction=0.046, pad=0.04, label='Power (dB)')

    # Right: |error| from true
    err_abs = np.abs(err_map_dB - 20)
    im2 = axes[1].imshow(err_abs, aspect='auto', origin='lower',
                         extent=[eps_factors[0], eps_factors[-1],
                                 delta_grid[0], delta_grid[-1]],
                         cmap='RdYlGn_r', vmin=0, vmax=1.5)
    axes[1].contour(eps_factors, delta_grid, err_abs, levels=[0.5, 1.0],
                    colors='black', linewidths=1.0, linestyles=['--', ':'])
    axes[1].set_xlabel(r'$\epsilon / \epsilon_0$', fontsize=12)
    axes[1].set_ylabel(r'Mismatch angle $\Delta$ (degrees)', fontsize=12)
    axes[1].set_title(r'$|\hat{\sigma}^2_{\rm RCB} - 20|$ dB  (green = robust)',
                      fontsize=12)
    plt.colorbar(im2, ax=axes[1], fraction=0.046, pad=0.04, label='|Error| (dB)')

    fig.suptitle('RCB parameter robustness: insensitive to both ε and Δ',
                 fontsize=14, y=1.02)
    plt.tight_layout()
    plt.savefig(f'{OUT_DIR}/new_fig5_rcb_heatmap.png', dpi=200, bbox_inches='tight')
    plt.close()
    print(f"  Saved: {OUT_DIR}/new_fig5_rcb_heatmap.png")


# =============================================================================
# Main
# =============================================================================

if __name__ == '__main__':
    import os
    os.makedirs(OUT_DIR, exist_ok=True)

    plot_g_function()
    plot_covariance_structure()
    plot_scb_degradation_vs_delta()
    plot_steering_convergence()
    plot_rcb_heatmap()

    print("\nAll 5 new figures generated successfully!")
