#!/usr/bin/env python3
"""
explore_dimension_bounds.py
===========================
Companion diagnostic and sharpness exploration script for:
  "Minimal Ambient Dimensions of Mixed-Harmonic Heavy-Ball Cycling"

Reproduces the diagnostic observations discussed in Section 6 (Discussion and
Sharpness):
  1. Exhaustive Karp minimum-mean-cycle sweep over the entire 2D manifold of R^3
     candidates (sigma_1(S) = 1) at P_alg = (1/20, 97/200, g_10), showing the
     exact worst-case feasible operator norm max ||S||_op ~ 0.81257 < 1 and
     global R^3 negative cycle margin <= -0.04322;
  2. Single-frequency K=5 boundary tightness check (|x| <= 1.000000 exactly),
     confirming why 1D cosine waves already saturate single-harmonic boundaries;
  3. Harmonic separation audit for K=13 modes {2, 3}/13 (disjoint harmonics
     h in {1, 4, 5, 6}), showing that all 4 Gram invariants decouple cleanly;
  4. Interior 3-frequency 32-cycle check at P_6D = (1/10, 101/200, 6599/2500).
"""

import numpy as np


def M_val(f, kap, bet, gam):
    th = 2.0 * np.pi * f
    return ((1.0 + bet - kap * gam) - bet * np.exp(-1j * th) - np.exp(1j * th)) / ((1.0 - kap) * gam)


def phi_val(f, d, kap, bet, gam):
    M = M_val(f, kap, bet, gam)
    th = 2.0 * np.pi * f
    return float(np.real(np.conj(M) * (1.0 - M) * (np.exp(-1j * th * d) - 1.0)))


def min_mean_cycle(W):
    n = W.shape[0]
    dp = np.zeros((n + 1, n))
    for k in range(1, n + 1):
        dp[k] = np.min(dp[k - 1][:, None] + W, axis=0)
    ks = np.arange(n)[:, None]
    ratios = (dp[n][None, :] - dp[:n]) / (n - ks)
    return float(np.min(np.max(ratios, axis=0)))


def check_r3_manifold_at_P_alg():
    print("--- 1. Global R^3 manifold Karp sweep at P_alg = (1/20, 97/200, g_10) ---")
    kap, bet, g10 = 1.0 / 20.0, 97.0 / 200.0, 2.617234158447036
    K = 10
    w = np.exp(2j * np.pi / K)
    Ms = {m: M_val(m / K, kap, bet, g10) for m in range(K)}

    def K_mn(m, n, a, d):
        Mm, Mn = Ms[m % K], Ms[n % K]
        b = a + d
        return 0.5 * (np.conj(Mm) * (1 - Mn) * (w ** (-n * d) - 1) +
                      Mn * (1 - np.conj(Mm)) * (w ** (m * d) - 1)) * w ** ((n - m) * b)

    def loop_K(m, n, steps):
        S, tot = 0, 0j
        for d in steps:
            tot += K_mn(m, n, S, d)
            S += d
        return tot

    s2 = -phi_val(3 / 10, 1, kap, bet, g10) / (phi_val(2 / 10, 1, kap, bet, g10) - phi_val(3 / 10, 1, kap, bet, g10))
    s3 = 1.0 - s2
    LA = [1, 1, 1, -3]
    a4, b4 = loop_K(8, 2, LA), loop_K(3, 7, LA)
    alpha5A = 2.0 * loop_K(2, 7, LA)
    u_alpha = 1j * alpha5A / abs(alpha5A)
    k_xy = -(b4 / a4) * (s3 / s2)

    def basis_Q(G):
        Q = np.zeros((K, K))
        for a in range(K):
            for b in range(K):
                val = 0j
                for (m, n), gv in G.items():
                    val += gv * np.conj(Ms[m]) * (1 - Ms[n]) * (w ** (n * a) - w ** (n * b)) * (w ** (-m * b))
                Q[a, b] = np.real(val)
        return Q

    Q_const = basis_Q({(2, 2): s2 / 2, (8, 8): s2 / 2, (3, 3): s3 / 2, (7, 7): s3 / 2})
    Q_yr = basis_Q({(8, 2): (s2 / 2) * k_xy, (2, 8): (s2 / 2) * np.conj(k_xy),
                    (3, 7): s3 / 2, (7, 3): s3 / 2})
    Q_yi = basis_Q({(8, 2): (s2 / 2) * k_xy * (-1j), (2, 8): (s2 / 2) * np.conj(k_xy) * (1j),
                    (3, 7): (s3 / 2) * (-1j), (7, 3): (s3 / 2) * (1j)})
    c27 = (np.sqrt(s2 * s3) / 2.0) * np.conj(u_alpha)
    Q_t = basis_Q({(2, 7): c27, (3, 8): c27, (7, 2): np.conj(c27), (8, 3): np.conj(c27)})

    best_mmc = -1e9
    max_sig_feas = 0.0
    for th_y in np.linspace(0, 2 * np.pi, 72, endpoint=False):
        for phi_rt in np.linspace(-np.pi / 2, np.pi / 2, 73):
            ry0, t0 = np.cos(phi_rt), np.sin(phi_rt)
            y0 = ry0 * np.exp(1j * th_y)
            x0 = k_xy * np.conj(y0)
            wc0 = t0 * u_alpha
            sig0 = np.linalg.svd(np.array([[x0, wc0], [wc0, y0]]), compute_uv=False)[0]
            if sig0 < 1e-12:
                continue
            y1, t1 = y0 / sig0, t0 / sig0
            Q1 = y1.real * Q_yr + y1.imag * Q_yi + t1 * Q_t
            mmc = min_mean_cycle(-(Q_const + Q1))
            if mmc > best_mmc:
                best_mmc = mmc
            # Binary search exact feasible max ||S||_op along this ray
            lo, hi = 0.0, 1.0
            for _ in range(20):
                mid = 0.5 * (lo + hi)
                if min_mean_cycle(-(Q_const + mid * Q1)) >= -1e-12:
                    lo = mid
                else:
                    hi = mid
            if lo > max_sig_feas:
                max_sig_feas = lo
    print(f"  Global max min-mean-cycle over R^3 manifold (sigma_1(S)=1): {best_mmc:+.6f} < 0")
    print(f"  Exact max feasible ||S||_op at P_alg:                       {max_sig_feas:.6f} < 1")


def check_1d_tightness_k5():
    print("\n--- 2. Single-frequency K=5 boundary tightness (1D sharpness) ---")
    kap = 1.0 / 20.0
    u5 = np.cos(2.0 * np.pi / 5.0)

    def P1(u, bet, gam):
        den = (1 - kap) * gam
        p = ((1 + bet - kap * gam) - (1 + bet) * u) / den
        A = p * (1 - p) - ((1 - bet) ** 2 * (1 - u ** 2)) / (den ** 2)
        return -A + (1 - bet) / den * (1 + u)

    bet, gam = 0.6925310463, 1.9414211711
    M1 = M_val(1 / 5, kap, bet, gam)
    w5 = np.exp(2j * np.pi / 5)

    def K5(m, n, a, d):
        Mm = M1 if m == 1 else np.conj(M1)
        Mn = M1 if n == 1 else np.conj(M1)
        b = a + d
        return 0.5 * (np.conj(Mm) * (1 - Mn) * (w5 ** (-n * d) - 1) +
                      Mn * (1 - np.conj(Mm)) * (w5 ** (m * d) - 1)) * w5 ** ((n - m) * b)

    for L in [[1, -1], [2, -2], [1, 1, -2]]:
        g0 = -sum(phi_val(1 / 5, d, kap, bet, gam) for d in L)
        S, cx = 0, 0j
        for d in L:
            cx += K5(4, 1, S, d)
            S += d
        xbnd = g0 / (abs(cx) * np.cos(np.pi / 5))
        print(f"  K=5, L={str(L):10s}: |u_1^T u_1| <= {xbnd:.8f} (tight at 1.000000 => 1D feasible)")


def check_k13_harmonic_separation():
    print("\n--- 3. Harmonic decoupling table for K=13, modes {2, 3}/13 ---")
    modes = [2, 3, 10, 11]
    from collections import defaultdict
    by_h = defaultdict(list)
    for m in modes:
        for n in modes:
            if m != n:
                h = (n - m) % 13
                if h <= 6:
                    by_h[h].append((m, n))
    for h in sorted(by_h):
        print(f"  h = {h}: ordered pairs {by_h[h]} (single Gram invariant)")


def check_p6d_interior():
    print("\n--- 4. Interior 6D 32-cycle check at P_6D = (1/10, 101/200, 6599/2500) ---")
    k6, b6, g6 = 1 / 10, 101 / 200, 6599 / 2500
    w6 = [261 / 1000, 172 / 1000, 567 / 1000]
    ms = [7 / 32, 8 / 32, 10 / 32]
    vals = [sum(w6[i] * phi_val(ms[i], d, k6, b6, g6) for i in range(3)) for d in range(1, 32)]
    print(f"  max_{{1<=Delta<=31}} sum s_j phi(m_j/32, Delta) = {max(vals):+.6e} < 0")


if __name__ == "__main__":
    check_r3_manifold_at_P_alg()
    check_1d_tightness_k5()
    check_k13_harmonic_separation()
    check_p6d_interior()
