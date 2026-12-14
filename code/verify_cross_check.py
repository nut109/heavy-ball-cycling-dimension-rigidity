#!/usr/bin/env python3
"""
verify_cross_check.py
=====================
Independent second implementation cross-checking every certificate in
`code/certify_minimal_dimension.py` using an entirely separate arithmetic stack:

  - Arbitrary-precision `decimal.Decimal` (80 decimal digits) with explicit
    directed outward rounding (`ROUND_FLOOR` for lower endpoints,
    `ROUND_CEILING` for upper endpoints);
  - Independent trigonometric and Chebyshev evaluation (recurrence-based,
    independent of rational polynomial division);
  - Direct explicit trajectory construction in R^4 (10-cycle at P_alg) and
    R^6 (21-cycle at P_21), verifying the Heavy-Ball recurrence and all K^2
    Taylor-Hendrickx-Glineur interpolation inequalities I_{kappa,1}(z_a, z_b) <= 0
    directly on real Euclidean coordinates;
  - Independent grid + derivative-bound positivity cross-check of P_cv(u),
    R_7(u), and R_20(u) on [-1, 1], confirming the exact rational Sturm proofs.

Zero third-party dependencies (Python standard library only: `decimal`, `math`).
"""

from decimal import Decimal, localcontext, ROUND_FLOOR, ROUND_CEILING
import math
import time

PREC = 80


def _d_add_lo(a: Decimal, b: Decimal) -> Decimal:
    with localcontext() as ctx:
        ctx.prec = PREC
        ctx.rounding = ROUND_FLOOR
        return a + b


def _d_add_hi(a: Decimal, b: Decimal) -> Decimal:
    with localcontext() as ctx:
        ctx.prec = PREC
        ctx.rounding = ROUND_CEILING
        return a + b


def _d_sub_lo(a: Decimal, b: Decimal) -> Decimal:
    with localcontext() as ctx:
        ctx.prec = PREC
        ctx.rounding = ROUND_FLOOR
        return a - b


def _d_sub_hi(a: Decimal, b: Decimal) -> Decimal:
    with localcontext() as ctx:
        ctx.prec = PREC
        ctx.rounding = ROUND_CEILING
        return a - b


def _d_mul_lo(a: Decimal, b: Decimal) -> Decimal:
    with localcontext() as ctx:
        ctx.prec = PREC
        ctx.rounding = ROUND_FLOOR
        return a * b


def _d_mul_hi(a: Decimal, b: Decimal) -> Decimal:
    with localcontext() as ctx:
        ctx.prec = PREC
        ctx.rounding = ROUND_CEILING
        return a * b


def _d_div_lo(a: Decimal, b: Decimal) -> Decimal:
    with localcontext() as ctx:
        ctx.prec = PREC
        ctx.rounding = ROUND_FLOOR
        return a / b


def _d_div_hi(a: Decimal, b: Decimal) -> Decimal:
    with localcontext() as ctx:
        ctx.prec = PREC
        ctx.rounding = ROUND_CEILING
        return a / b


def _d_sqrt_lo(a: Decimal) -> Decimal:
    assert a >= 0
    with localcontext() as ctx:
        ctx.prec = PREC
        ctx.rounding = ROUND_FLOOR
        return a.sqrt()


def _d_sqrt_hi(a: Decimal) -> Decimal:
    assert a >= 0
    with localcontext() as ctx:
        ctx.prec = PREC
        ctx.rounding = ROUND_CEILING
        return a.sqrt()


class DIv:
    """Directed outward-rounded 80-digit Decimal interval [lo, hi]."""
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        if isinstance(lo, DIv):
            assert hi is None
            self.lo, self.hi = lo.lo, lo.hi
        else:
            l = lo if isinstance(lo, Decimal) else Decimal(lo)
            h = l if hi is None else (hi if isinstance(hi, Decimal) else Decimal(hi))
            assert l <= h, f"Invalid DIv: {l} > {h}"
            self.lo, self.hi = l, h

    @staticmethod
    def wrap(x):
        return x if isinstance(x, DIv) else DIv(x)

    @staticmethod
    def rat(p: int, q: int):
        return DIv(_d_div_lo(Decimal(p), Decimal(q)), _d_div_hi(Decimal(p), Decimal(q)))

    def mid(self) -> Decimal:
        with localcontext() as ctx:
            ctx.prec = PREC
            return (self.lo + self.hi) / Decimal(2)

    def width(self) -> Decimal:
        return _d_sub_hi(self.hi, self.lo)

    def __neg__(self):
        return DIv(self.hi.copy_negate(), self.lo.copy_negate())

    def __add__(self, other):
        o = DIv.wrap(other)
        return DIv(_d_add_lo(self.lo, o.lo), _d_add_hi(self.hi, o.hi))

    def __radd__(self, other):
        return DIv.wrap(other) + self

    def __sub__(self, other):
        o = DIv.wrap(other)
        return DIv(_d_sub_lo(self.lo, o.hi), _d_sub_hi(self.hi, o.lo))

    def __rsub__(self, other):
        return DIv.wrap(other) - self

    def __mul__(self, other):
        o = DIv.wrap(other)
        ls = [_d_mul_lo(self.lo, o.lo), _d_mul_lo(self.lo, o.hi),
              _d_mul_lo(self.hi, o.lo), _d_mul_lo(self.hi, o.hi)]
        hs = [_d_mul_hi(self.lo, o.lo), _d_mul_hi(self.lo, o.hi),
              _d_mul_hi(self.hi, o.lo), _d_mul_hi(self.hi, o.hi)]
        return DIv(min(ls), max(hs))

    def __rmul__(self, other):
        return DIv.wrap(other) * self

    def __truediv__(self, other):
        o = DIv.wrap(other)
        if o.lo <= 0 <= o.hi:
            raise ZeroDivisionError("DIv division by interval containing 0")
        inv = DIv(_d_div_lo(Decimal(1), o.hi), _d_div_hi(Decimal(1), o.lo))
        return self * inv

    def __rtruediv__(self, other):
        return DIv.wrap(other) / self

    def sq(self):
        if self.lo >= 0:
            return DIv(_d_mul_lo(self.lo, self.lo), _d_mul_hi(self.hi, self.hi))
        if self.hi <= 0:
            return DIv(_d_mul_lo(self.hi, self.hi), _d_mul_hi(self.lo, self.lo))
        m = max(self.lo.copy_negate(), self.hi)
        return DIv(Decimal(0), _d_mul_hi(m, m))

    def sqrt(self):
        return DIv(_d_sqrt_lo(self.lo), _d_sqrt_hi(self.hi))

    def abs_iv(self):
        if self.lo >= 0:
            return self
        if self.hi <= 0:
            return -self
        return DIv(Decimal(0), max(self.lo.copy_negate(), self.hi))

    def strictly_pos(self) -> bool:
        return self.lo > 0

    def strictly_neg(self) -> bool:
        return self.hi < 0


class CDIv:
    """Complex 80-digit directed-rounded Decimal interval."""
    __slots__ = ("re", "im")

    def __init__(self, re, im=0):
        self.re = DIv.wrap(re)
        self.im = DIv.wrap(im)

    @staticmethod
    def wrap(z):
        return z if isinstance(z, CDIv) else CDIv(z, 0)

    def conj(self):
        return CDIv(self.re, -self.im)

    def __neg__(self):
        return CDIv(-self.re, -self.im)

    def __add__(self, o):
        o = CDIv.wrap(o)
        return CDIv(self.re + o.re, self.im + o.im)

    def __sub__(self, o):
        o = CDIv.wrap(o)
        return CDIv(self.re - o.re, self.im - o.im)

    def __mul__(self, o):
        o = CDIv.wrap(o)
        return CDIv(self.re * o.re - self.im * o.im, self.re * o.im + self.im * o.re)

    def __truediv__(self, o):
        o = CDIv.wrap(o)
        d = o.abs_sq()
        num = self * o.conj()
        return CDIv(num.re / d, num.im / d)

    def abs_sq(self) -> DIv:
        return self.re.sq() + self.im.sq()

    def abs_iv(self) -> DIv:
        return self.abs_sq().sqrt()


def div_pi() -> DIv:
    """Directed 80-digit Decimal enclosure of pi via 16*atan(1/5) - 4*atan(1/239)."""
    def atan_inv(m: int, terms: int) -> DIv:
        s = DIv(0)
        p = DIv(m)
        m2 = DIv(m * m)
        for k in range(terms):
            t = DIv(1) / (DIv(2 * k + 1) * p)
            s = s + t if k % 2 == 0 else s - t
            p = p * m2
        rem = DIv(1) / (DIv(2 * terms + 1) * p)
        return DIv(min(s.lo, (s - rem).lo), max(s.hi, (s + rem).hi))
    return DIv(16) * atan_inv(5, 58) - DIv(4) * atan_inv(239, 25)


DPI = div_pi()
_TRIG_CACHE = {}


def div_cos_sin_2pi(m: int, K: int):
    key = (m % K, K)
    if key in _TRIG_CACHE:
        return _TRIG_CACHE[key]
    mm = m % K
    if mm == 0:
        res = (DIv(1), DIv(0))
    elif 2 * mm == K:
        res = (DIv(-1), DIv(0))
    elif 4 * mm == K:
        res = (DIv(0), DIv(1))
    elif 4 * mm == 3 * K:
        res = (DIv(0), DIv(-1))
    else:
        # Reduce to first quadrant [0, pi/2]
        def cs_q1(th: DIv):
            assert th.lo >= 0 and th.hi <= _d_div_lo(DPI.lo, Decimal(2))
            def eval_c(x: Decimal):
                s = DIv(0)
                num = DIv(1)
                den = DIv(1)
                x2 = DIv(x).sq()
                for k in range(34):
                    t = num / den
                    s = s + t if k % 2 == 0 else s - t
                    num = num * x2
                    den = den * DIv((2 * k + 1) * (2 * k + 2))
                rem = num / den
                return DIv(min(s.lo, (s - rem).lo), max(s.hi, (s + rem).hi))
            def eval_s(x: Decimal):
                s = DIv(0)
                num = DIv(x)
                den = DIv(1)
                x2 = DIv(x).sq()
                for k in range(34):
                    t = num / den
                    s = s + t if k % 2 == 0 else s - t
                    num = num * x2
                    den = den * DIv((2 * k + 2) * (2 * k + 3))
                rem = num / den
                return DIv(min(s.lo, (s - rem).lo), max(s.hi, (s + rem).hi))
            return DIv(eval_c(th.hi).lo, eval_c(th.lo).hi), DIv(eval_s(th.lo).lo, eval_s(th.hi).hi)

        if 4 * mm < K:
            c, s = cs_q1(DIv.rat(2 * mm, K) * DPI)
            res = (c, s)
        elif 2 * mm < K:
            c, s = cs_q1(DIv.rat(K - 2 * mm, K) * DPI)
            res = (-c, s)
        elif 4 * mm < 3 * K:
            c, s = cs_q1(DIv.rat(2 * mm - K, K) * DPI)
            res = (-c, -s)
        else:
            c, s = cs_q1(DIv.rat(2 * K - 2 * mm, K) * DPI)
            res = (c, -s)
    _TRIG_CACHE[key] = res
    return res


def div_M(m: int, K: int, kap: DIv, bet: DIv, gam: DIv) -> CDIv:
    c, s = div_cos_sin_2pi(m, K)
    den = (DIv(1) - kap) * gam
    p = ((DIv(1) + bet - kap * gam) - (DIv(1) + bet) * c) / den
    q = ((DIv(1) - bet) * s) / den
    return CDIv(p, -q)


def div_phi(m: int, K: int, d: int, kap: DIv, bet: DIv, gam: DIv) -> DIv:
    M = div_M(m, K, kap, bet, gam)
    p, q = M.re, -M.im
    A = p * (DIv(1) - p) - q.sq()
    cd, sd = div_cos_sin_2pi(m * d, K)
    return A * (cd - DIv(1)) + q * sd


def div_P_d_eval_jet(d: int, u: DIv, kap: DIv, bet: DIv, gam: DIv):
    """
    Independent recurrence-based evaluation of (P_d(u), P_d'(u)) using first-order
    dual-number interval arithmetic (zero polynomial division):
      Q_n = (1-T_n)/(1-u): Q_0=0, Q_1=1, Q_{n+1} = 2u Q_n - Q_{n-1} + 2,
      Q'_{n+1} = 2 Q_n + 2u Q'_n - Q'_{n-1};
      U_{n-1}: U_0=1, U_1=2u, U_{k+1} = 2u U_k - U_{k-1},
      U'_{k+1} = 2 U_k + 2u U'_k - U'_{k-1}.
    """
    ad = abs(d)
    sgn = DIv(1 if d > 0 else -1)
    den = (DIv(1) - kap) * gam
    p0 = (DIv(1) + bet - kap * gam) / den
    p1 = -(DIv(1) + bet) / den
    p = p0 + p1 * u
    dp = p1
    c_q = (DIv(1) - bet).sq() / den.sq()
    A = p * (DIv(1) - p) - c_q * (DIv(1) - u.sq())
    dA = dp * (DIv(1) - DIv(2) * p) + DIv(2) * c_q * u

    q0, q1 = DIv(0), DIv(1)
    dq0, dq1 = DIv(0), DIv(0)
    for _ in range(2, ad + 1):
        nq = DIv(2) * u * q1 - q0 + DIv(2)
        ndq = DIv(2) * q1 + DIv(2) * u * dq1 - dq0
        q0, q1, dq0, dq1 = q1, nq, dq1, ndq
    Q_ad, dQ_ad = q1, dq1

    if ad == 1:
        U_ad_1, dU_ad_1 = DIv(1), DIv(0)
    else:
        u0, u1 = DIv(1), DIv(2) * u
        du0, du1 = DIv(0), DIv(2)
        for _ in range(2, ad):
            nu = DIv(2) * u * u1 - u0
            ndu = DIv(2) * u1 + DIv(2) * u * du1 - du0
            u0, u1, du0, du1 = u1, nu, du1, ndu
        U_ad_1, dU_ad_1 = u1, du1

    c_lin = sgn * ((DIv(1) - bet) / den)
    val = -A * Q_ad + c_lin * (DIv(1) + u) * U_ad_1
    dval = -(dA * Q_ad + A * dQ_ad) + c_lin * (U_ad_1 + (DIv(1) + u) * dU_ad_1)
    return val, dval


def div_P_d_eval(d: int, u: DIv, kap: DIv, bet: DIv, gam: DIv) -> DIv:
    return div_P_d_eval_jet(d, u, kap, bet, gam)[0]


def div_loop_K(m: int, n: int, K: int, steps, Ms, ws) -> CDIv:
    assert sum(steps) == 0
    Mm_c = Ms[m % K].conj()
    Mn = Ms[n % K]
    c1 = Mm_c * (CDIv(1, 0) - Mn)
    c2 = Mn * (CDIv(1, 0) - Mm_c)
    half = CDIv(DIv.rat(1, 2), 0)
    S = 0
    tot = CDIv(0, 0)
    for d in steps:
        b = S + d
        term = half * (c1 * (ws[(-n * d) % K] - CDIv(1, 0)) +
                       c2 * (ws[(m * d) % K] - CDIv(1, 0))) * ws[((n - m) * b) % K]
        tot = tot + term
        S = b
    return tot


def verify_explicit_real_trajectory(K: int, modes, weights_s, kap: DIv, bet: DIv, gam: DIv, active_deltas):
    """
    Construct explicit real vectors z_t in R^{2r}, gradients g_t, and function
    values f_t, and directly verify:
      (1) exact Heavy-Ball recurrence z_{t+1} = (1+beta)z_t - beta z_{t-1} - gamma g_t;
      (2) all K^2 Taylor-Hendrickx-Glineur interpolation inequalities I_{kappa,1}(z_a, z_b) <= 0
          (with strict < 0 for every non-active step (b - a) mod K not in active_deltas).
    """
    r = len(modes)
    d_amb = 2 * r
    amps = [w.sqrt() for w in weights_s]
    # z_t = (sqrt(s_1) cos(2pi m_1 t/K), sqrt(s_1) sin(2pi m_1 t/K), ...) in R^{2r}
    zs = []
    for t in range(K):
        vec = []
        for idx, m in enumerate(modes):
            c, s = div_cos_sin_2pi(m * t, K)
            vec.append(amps[idx] * c)
            vec.append(amps[idx] * s)
        zs.append(vec)
    # Gradients g_t = ((1+beta)z_t - beta z_{t-1} - z_{t+1}) / gamma
    gs = []
    us = []
    fs = []
    one_m_k = DIv(1) - kap
    half = DIv.rat(1, 2)
    for t in range(K):
        zm = zs[(t - 1) % K]
        z0 = zs[t]
        zp = zs[(t + 1) % K]
        g = [((DIv(1) + bet) * z0[j] - bet * zm[j] - zp[j]) / gam for j in range(d_amb)]
        u = [(g[j] - kap * z0[j]) / one_m_k for j in range(d_amb)]
        # Choose f_t so tilde_D_t == 0 identically: f_t = (kappa/2)||z_t||^2 + ((1-kappa)/2)||u_t||^2
        z_sq = sum((x.sq() for x in z0), DIv(0))
        u_sq = sum((x.sq() for x in u), DIv(0))
        ft = half * kap * z_sq + half * one_m_k * u_sq
        gs.append(g)
        us.append(u)
        fs.append(ft)
        # Re-check Heavy-Ball step residual contains 0
        for j in range(d_amb):
            res = zp[j] - ((DIv(1) + bet) * z0[j] - bet * zm[j] - gam * g[j])
            assert res.lo <= 0 <= res.hi

    # Check ALL K^2 interpolation inequalities I_{kappa, 1}(z_a, z_b) <= 0!
    max_nonactive = Decimal("-1e9")
    for a in range(K):
        for b in range(K):
            if a == b:
                continue
            delta = (b - a) % K
            dz = [zs[b][j] - zs[a][j] for j in range(d_amb)]
            dg = [gs[b][j] - gs[a][j] for j in range(d_amb)]
            ip_gb_dz = sum((gs[b][j] * dz[j] for j in range(d_amb)), DIv(0))
            dg_sq = sum((x.sq() for x in dg), DIv(0))
            dz_sq = sum((x.sq() for x in dz), DIv(0))
            ip_dg_dz = sum((dg[j] * dz[j] for j in range(d_amb)), DIv(0))
            I_ab = (fs[b] - fs[a] - ip_gb_dz +
                    (dg_sq + kap * dz_sq - DIv(2) * kap * ip_dg_dz) / (DIv(2) * one_m_k))
            if delta in active_deltas:
                assert I_ab.lo <= 0 <= I_ab.hi, f"Active I({a},{b}) does not enclose 0!"
            else:
                assert I_ab.strictly_neg(), f"Non-active I({a},{b}) not strictly negative!"
                if I_ab.hi > max_nonactive:
                    max_nonactive = I_ab.hi
    return max_nonactive


def div_poly_add(a, b):
    n = max(len(a), len(b))
    res = [DIv(0)] * n
    for i, c in enumerate(a):
        res[i] = res[i] + c
    for i, c in enumerate(b):
        res[i] = res[i] + c
    return res


def div_poly_sub(a, b):
    return div_poly_add(a, [-c for c in b])


def div_poly_mul(a, b):
    res = [DIv(0)] * (len(a) + len(b) - 1)
    for i, ca in enumerate(a):
        for j, cb in enumerate(b):
            res[i + j] = res[i + j] + ca * cb
    return res


def div_poly_scale(a, s: DIv):
    return [c * s for c in a]


def div_poly_eval_jet(coeffs, x: DIv):
    """Horner evaluation of (p(x), p'(x)) in directed Decimal-80 interval arithmetic."""
    val = DIv(0)
    dval = DIv(0)
    for c in reversed(coeffs):
        dval = dval * x + val
        val = val * x + c
    return val, dval


def div_poly_exact_quotient(P_coeffs, D_coeffs):
    """Top-down interval polynomial quotient R(u) = P(u) / D(u) when algebraically exact."""
    a = list(P_coeffs)
    deg_a = len(a) - 1
    deg_d = len(D_coeffs) - 1
    assert deg_a >= deg_d
    q = [DIv(0)] * (deg_a - deg_d + 1)
    lead_d = D_coeffs[-1]
    for deg in range(deg_a - deg_d, -1, -1):
        coef = a[deg + deg_d] / lead_d
        q[deg] = coef
        for i in range(deg_d + 1):
            a[deg + i] = a[deg + i] - coef * D_coeffs[i]
    return q, a[:deg_d]


def div_P_d_poly(d: int, kap: DIv, bet: DIv, gam: DIv):
    """Build P_d(u) monomial coefficients in DIv via division-free Chebyshev recurrences."""
    ad = abs(d)
    sgn = DIv(1 if d > 0 else -1)
    den = (DIv(1) - kap) * gam
    p = [(DIv(1) + bet - kap * gam) / den, -(DIv(1) + bet) / den]
    one_m_p = [DIv(1) - p[0], -p[1]]
    c_q = (DIv(1) - bet).sq() / den.sq()
    A = div_poly_sub(div_poly_mul(p, one_m_p), [c_q, DIv(0), -c_q])

    # Q_n(u) = (1 - T_n(u)) / (1 - u): Q_0 = 0, Q_1 = 1, Q_{n+1} = 2u Q_n - Q_{n-1} + 2
    two_u = [DIv(0), DIv(2)]
    q0, q1 = [DIv(0)], [DIv(1)]
    for _ in range(2, ad + 1):
        nq = div_poly_add(div_poly_sub(div_poly_mul(two_u, q1), q0), [DIv(2)])
        q0, q1 = q1, nq
    Q_ad = q1

    # U_{n-1}(u): U_0 = 1, U_1 = 2u, U_{k+1} = 2u U_k - U_{k-1}
    if ad == 1:
        U_ad_1 = [DIv(1)]
    else:
        u0, u1 = [DIv(1)], [DIv(0), DIv(2)]
        for _ in range(2, ad):
            nu = div_poly_sub(div_poly_mul(two_u, u1), u0)
            u0, u1 = u1, nu
        U_ad_1 = u1

    t1 = div_poly_mul([-c for c in A], Q_ad)
    t2 = div_poly_scale(div_poly_mul([DIv(1), DIv(1)], U_ad_1), sgn * ((DIv(1) - bet) / den))
    return div_poly_add(t1, t2)


def div_linear_solve(A, b):
    """Rigorous directed Decimal-80 interval Gaussian elimination with partial pivoting."""
    n = len(b)
    M = [[DIv.wrap(A[i][j]) for j in range(n)] + [DIv.wrap(b[i])] for i in range(n)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(M[r][col].mid()))
        M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        if pv.lo <= 0 <= pv.hi:
            raise ZeroDivisionError(f"DIv pivot contains 0 at col {col}")
        for r in range(col + 1, n):
            fac = M[r][col] / pv
            M[r][col] = DIv(0)
            for c in range(col + 1, n + 1):
                M[r][c] = M[r][c] - fac * M[col][c]
    x = [DIv(0)] * n
    for r in range(n - 1, -1, -1):
        s = M[r][n]
        for c in range(r + 1, n):
            s = s - M[r][c] * x[c]
        x[r] = s / M[r][r]
    return x


def verify_poly_pos_cover(coeffs, lower_bound: DIv = None, label: str = "poly") -> int:
    """
    Rigorous adaptive centered mean-value branch-and-bound proof that
    p(u) > lower_bound for ALL u in [-1, 1] (completely independent of Sturm sequences).
    Returns number of certified covering sub-boxes.
    """
    lb = DIv(0) if lower_bound is None else lower_bound
    stack = [DIv(Decimal(-1), Decimal(1))]
    leaves = 0
    while stack:
        box = stack.pop()
        m_dec = box.mid()
        assert box.lo <= m_dec <= box.hi
        m = DIv(m_dec)
        val_m = div_poly_eval_jet(coeffs, m)[0] - lb
        dval_b = div_poly_eval_jet(coeffs, box)[1]
        encl = val_m + dval_b * (box - m)
        if encl.strictly_pos():
            leaves += 1
        else:
            assert box.width() > Decimal("1e-20"), f"Branch-and-bound failed to certify {label} > lb"
            stack.append(DIv(box.lo, m_dec))
            stack.append(DIv(m_dec, box.hi))
    return leaves


def cross_check_cert_0():
    print("=" * 78)
    print("CROSS-CHECK 0 (Decimal-80 Directed): Theorem 1(3) at P_cv")
    print("=" * 78)
    kap, bet, gam = DIv.rat(1, 20), DIv.rat(97, 200), DIv.rat(261723, 100000)
    wts = [(-9, DIv.rat(267, 100000)), (-3, DIv.rat(19201, 100000)),
           (1, DIv.rat(80397, 100000)), (10, DIv.rat(135, 100000))]
    eps_cert = DIv.rat(534, 10**9)

    def eval_Pcv_centered(box: DIv) -> DIv:
        m = DIv(box.mid())
        val_m = sum((w * div_P_d_eval_jet(d, m, kap, bet, gam)[0] for d, w in wts), DIv(0)) - eps_cert
        dval_b = sum((w * div_P_d_eval_jet(d, box, kap, bet, gam)[1] for d, w in wts), DIv(0))
        rad = box - m
        return val_m + dval_b * rad

    # Adaptive centered mean-value subdivision cover of [-1, 1]
    stack = [DIv(Decimal(-1), Decimal(1))]
    leaves = 0
    while stack:
        box = stack.pop()
        v = eval_Pcv_centered(box)
        if v.strictly_pos():
            leaves += 1
        else:
            assert box.width() > Decimal("1e-20"), "Bisection failed to certify P_cv > 5.34e-7"
            m = box.mid()
            stack.append(DIv(box.lo, m))
            stack.append(DIv(m, box.hi))
    print(f"  [PASS] Recurrence-based Decimal-80 centered branch-and-bound certifies P_cv(u) > 5.34e-7")
    print(f"         Certified in {leaves} interval sub-boxes covering [-1, 1] (zero polynomial division)")


def cross_check_cert_1():
    print("\n" + "=" * 78)
    print("CROSS-CHECK 1 (Decimal-80 Directed): Main Theorem A (3D vs 4D at P_alg)")
    print("=" * 78)
    kap, bet = DIv.rat(1, 20), DIv.rat(97, 200)
    K = 10
    sqrt5 = DIv(5).sqrt()
    u2 = (sqrt5 - DIv(1)) / DIv(4)
    u3 = -u2

    def det10(g_dec: Decimal) -> DIv:
        g = DIv(g_dec)
        return (div_P_d_eval(1, u2, kap, bet, g) * div_P_d_eval(-3, u3, kap, bet, g)
                - div_P_d_eval(1, u3, kap, bet, g) * div_P_d_eval(-3, u2, kap, bet, g))

    lo, hi = Decimal("2.61"), Decimal("2.62")
    vlo = det10(lo)
    assert vlo.strictly_pos() != det10(hi).strictly_pos()
    for _ in range(180):
        mid = DIv(lo, hi).mid()
        vm = det10(mid)
        if vm.lo <= 0 <= vm.hi:
            break
        if vm.strictly_pos() == vlo.strictly_pos():
            lo, vlo = mid, vm
        else:
            hi = mid
    g10 = DIv(lo, hi)
    assert g10.width() < Decimal("1e-50")
    print(f"  [PASS] Independent 50-digit Decimal IVT bracket: g_10 width = {float(g10.width()):.2e}")

    # Direct explicit R^4 trajectory verification of ALL 100 THG inequalities!
    p2_1 = div_phi(2, K, 1, kap, bet, g10)
    p3_1 = div_phi(3, K, 1, kap, bet, g10)
    s2 = -p3_1 / (p2_1 - p3_1)
    s3 = DIv(1) - s2
    max_I = verify_explicit_real_trajectory(K, [2, 3], [s2, s3], kap, bet, g10, {1, 7})
    print(f"  [PASS] Explicit R^4 10-cycle verified directly on real coordinates:")
    print(f"         All 100 THG inequalities satisfied (max non-active I(z_a,z_b) <= {float(max_I):+.6e} < 0)")

    # Cross-check all-K collapse polynomial R_7(u) > 0.031 > 0 on [-1, 1] via centered B&B cover!
    lags10 = [-9, -3, 1, 10]
    P10_jets_u2 = {d: div_P_d_eval_jet(d, u2, kap, bet, g10) for d in lags10}
    P10_jets_u3 = {d: div_P_d_eval_jet(d, u3, kap, bet, g10) for d in lags10}
    A10 = [
        [P10_jets_u2[-9][0], P10_jets_u2[-3][0], DIv(0)],
        [P10_jets_u2[-9][1], P10_jets_u2[-3][1], P10_jets_u2[10][1]],
        [P10_jets_u3[-9][1], P10_jets_u3[-3][1], P10_jets_u3[10][1]],
    ]
    b10 = [-P10_jets_u2[1][0], -P10_jets_u2[1][1], -P10_jets_u3[1][1]]
    sol10 = div_linear_solve(A10, b10)
    lam10_raw = {-9: sol10[0], -3: sol10[1], 1: DIv(1), 10: sol10[2]}
    lam10_sum = sum(lam10_raw.values(), DIv(0))
    lam10 = {d: lam10_raw[d] / lam10_sum for d in lags10}
    for d in lags10:
        assert lam10[d].strictly_pos()
    P_tot10 = [DIv(0)] * 12
    for d in lags10:
        P_tot10 = div_poly_add(P_tot10, div_poly_scale(div_P_d_poly(d, kap, bet, g10), lam10[d]))
    c0_10 = (DIv(3) - sqrt5) / DIv(8)
    D2_10 = [-c0_10, DIv(0), DIv(1)]
    D4_10 = div_poly_mul(D2_10, D2_10)
    R7_div, rem7_div = div_poly_exact_quotient(P_tot10, D4_10)
    for rc in rem7_div:
        assert rc.lo <= 0 <= rc.hi
    leaves_R7 = verify_poly_pos_cover(R7_div, DIv.rat(31, 1000), label="R_7")
    print(f"  [PASS] Independent Decimal-80 centered B&B cover certifies R_7(u) > 0.031 on [-1, 1]")
    print(f"         Certified in {leaves_R7} interval sub-boxes (independent of Sturm)")

    # Cross-check Schur complement ||S||_op < 1 via L_A and L = [+1, -1]
    Ms = {m: div_M(m, K, kap, bet, g10) for m in range(K)}
    ws = {k: CDIv(*div_cos_sin_2pi(k, K)) for k in range(K)}
    LA, L11 = [1, 1, 1, -3], [1, -1]
    alpha1 = div_loop_K(2, 3, K, LA, Ms, ws)
    a4A = div_loop_K(8, 2, K, LA, Ms, ws)
    b4A = div_loop_K(3, 7, K, LA, Ms, ws)
    alpha5A = CDIv(2, 0) * div_loop_K(2, 7, K, LA, Ms, ws)
    assert alpha1.abs_sq().strictly_pos()
    k_xy = -(b4A / a4A) * CDIv(s3 / s2, 0)
    u_alpha = CDIv(-alpha5A.im / alpha5A.abs_iv(), alpha5A.re / alpha5A.abs_iv())
    neg_g0 = -(s2 * (div_phi(2, K, 1, kap, bet, g10) + div_phi(2, K, -1, kap, bet, g10))
               + s3 * (div_phi(3, K, 1, kap, bet, g10) + div_phi(3, K, -1, kap, bet, g10)))
    c_y = (div_loop_K(8, 2, K, L11, Ms, ws) * CDIv(s2 / DIv(2), 0) * k_xy
           + div_loop_K(3, 7, K, L11, Ms, ws) * CDIv(s3 / DIv(2), 0))
    c_t = (CDIv(2, 0) * div_loop_K(2, 7, K, L11, Ms, ws) * u_alpha.conj()).re * (s2 * s3).sqrt()
    A_c = DIv(2) * c_y.abs_iv() * ((DIv(1) + sqrt5) / DIv(4))
    B_c = c_t.abs_iv()
    norm_S_ub = max(((k_xy.abs_iv() / A_c) * neg_g0).hi, ((DIv(1) / B_c) * neg_g0).hi)
    assert norm_S_ub < 1
    print(f"  [PASS] Independent Decimal-80 Schur bound: ||S||_op <= {float(norm_S_ub):.12f} < 1 => d >= 4")


def cross_check_cert_2():
    print("\n" + "=" * 78)
    print("CROSS-CHECK 2 (Decimal-80 Directed): Main Theorem B (5D vs 6D at P_21)")
    print("=" * 78)
    bet, gam = DIv.rat(769, 1250), DIv.rat(89631, 40000)
    K = 21

    def det3(k_dec: Decimal) -> DIv:
        k = DIv(k_dec)
        M = [[div_phi(m, K, d, k, bet, gam) for m in [3, 4, 5]] for d in [1, 9, -4]]
        return (M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1])
                - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
                + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]))

    lo, hi = Decimal("0.00936"), Decimal("0.00937")
    vlo = det3(lo)
    assert vlo.strictly_pos() != det3(hi).strictly_pos()
    for _ in range(180):
        mid = DIv(lo, hi).mid()
        vm = det3(mid)
        if vm.lo <= 0 <= vm.hi:
            break
        if vm.strictly_pos() == vlo.strictly_pos():
            lo, vlo = mid, vm
        else:
            hi = mid
    kap21 = DIv(lo, hi)
    assert kap21.width() < Decimal("1e-50")
    print(f"  [PASS] Independent 50-digit Decimal IVT bracket: kappa_21 width = {float(kap21.width()):.2e}")

    # Direct explicit R^6 trajectory verification of ALL 441 THG inequalities!
    p31, p41, p51 = [div_phi(m, K, 1, kap21, bet, gam) for m in [3, 4, 5]]
    p39, p49, p59 = [div_phi(m, K, 9, kap21, bet, gam) for m in [3, 4, 5]]
    det2 = p31 * p49 - p41 * p39
    assert det2.abs_iv().strictly_pos()
    s3_r = (-p51 * p49 + p41 * p59) / det2
    s4_r = (-p31 * p59 + p51 * p39) / det2
    s_sum = s3_r + s4_r + DIv(1)
    s_star = [s3_r / s_sum, s4_r / s_sum, DIv(1) / s_sum]
    max_I = verify_explicit_real_trajectory(K, [3, 4, 5], s_star, kap21, bet, gam, {1, 9, 17})
    print(f"  [PASS] Explicit R^6 21-cycle verified directly on real coordinates:")
    print(f"         All 441 THG inequalities satisfied (max non-active I(z_a,z_b) <= {float(max_I):+.6e} < 0)")

    # Cross-check all-K collapse polynomial R_20(u) > 0.09 > 0 on [-1, 1] via centered B&B cover!
    lags21 = [-25, -12, -4, 1, 9, 21]
    unk21 = [-25, -12, -4, 9, 21]
    u_r21 = {m: div_cos_sin_2pi(m, K)[0] for m in [3, 4, 5]}
    jets21 = {m: {d: div_P_d_eval_jet(d, u_r21[m], kap21, bet, gam) for d in lags21} for m in [3, 4, 5]}
    A21, b21 = [], []
    for m in [3, 4]:
        A21.append([jets21[m][d][0] for d in unk21])
        b21.append(-jets21[m][1][0])
    for m in [3, 4, 5]:
        A21.append([jets21[m][d][1] for d in unk21])
        b21.append(-jets21[m][1][1])
    sol21 = div_linear_solve(A21, b21)
    lam21_raw = {d: sol21[i] for i, d in enumerate(unk21)}
    lam21_raw[1] = DIv(1)
    lam21_sum = sum(lam21_raw.values(), DIv(0))
    lam21 = {d: lam21_raw[d] / lam21_sum for d in lags21}
    for d in lags21:
        assert lam21[d].strictly_pos()
    P_tot21 = [DIv(0)] * 27
    for d in lags21:
        P_tot21 = div_poly_add(P_tot21, div_poly_scale(div_P_d_poly(d, kap21, bet, gam), lam21[d]))
    val_u5_21 = div_poly_eval_jet(P_tot21, u_r21[5])[0]
    assert val_u5_21.lo <= 0 <= val_u5_21.hi
    D3_21 = [DIv(1)]
    for m in [3, 4, 5]:
        D3_21 = div_poly_mul(D3_21, [-u_r21[m], DIv(1)])
    D6_21 = div_poly_mul(D3_21, D3_21)
    R20_div, rem20_div = div_poly_exact_quotient(P_tot21, D6_21)
    for rc in rem20_div:
        assert rc.lo <= 0 <= rc.hi
    leaves_R20 = verify_poly_pos_cover(R20_div, DIv.rat(9, 100), label="R_20")
    print(f"  [PASS] Independent Decimal-80 centered B&B cover certifies R_20(u) > 0.09 on [-1, 1]")
    print(f"         Certified in {leaves_R20} interval sub-boxes (independent of Sturm)")

    # Cross-check pure equality rigidity via L1, L2
    Ms = {m: div_M(m, K, kap21, bet, gam) for m in range(K)}
    ws = {k: CDIv(*div_cos_sin_2pi(k, K)) for k in range(K)}
    L1 = [1, 1, 1, 1, -4]
    L2 = [9, -4, -4, -4, 1, 1, 1]
    for (m, n) in [(3, 5), (18, 3), (17, 3), (16, 4), (16, 5)]:
        assert div_loop_K(m, n, K, L1, Ms, ws).abs_sq().strictly_pos()
    det_h1 = (div_loop_K(3, 4, K, L1, Ms, ws) * div_loop_K(4, 5, K, L2, Ms, ws)
              - div_loop_K(4, 5, K, L1, Ms, ws) * div_loop_K(3, 4, K, L2, Ms, ws))
    det_h8 = (CDIv(2, 0) * div_loop_K(16, 3, K, L1, Ms, ws) * div_loop_K(17, 4, K, L2, Ms, ws)
              - div_loop_K(17, 4, K, L1, Ms, ws) * CDIv(2, 0) * div_loop_K(16, 3, K, L2, Ms, ws))
    assert det_h1.abs_sq().strictly_pos() and det_h8.abs_sq().strictly_pos()
    print(f"  [PASS] Independent Decimal-80 equality rigidity: all 5 single kernels > 0,")
    print(f"         |det M_h1| = {float(det_h1.abs_iv().mid()):.8f} > 0, |det M_h8| = {float(det_h8.abs_iv().mid()):.8f} > 0")
    print(f"         => H = I_3, S = 0 => d >= 6")


def main():
    t0 = time.time()
    cross_check_cert_0()
    cross_check_cert_1()
    cross_check_cert_2()
    print("\n" + "=" * 78)
    print(f"INDEPENDENT DECIMAL-80 CROSS-VERIFICATION PASSED IN {time.time() - t0:.2f}s!")
    print("=" * 78)


if __name__ == "__main__":
    main()
