#!/usr/bin/env python3
"""
certify_minimal_dimension.py
============================
Zero-dependency, zero-floating-point-trust algebraic certification script
(pure Python standard library: `fractions.Fraction` and `math.gcd`) for:

  - Certificate 0 (Theorem 1(3)):
      Exact rational Sturm certification of the 11th-degree bilateral OZF
      no-cycle polynomial P_cv(u) > 5.34e-7 on [-1, 1] at
      P_cv = (1/20, 97/200, 261723/100000).

  - Certificate 1 (Main Theorem A -- Sharp 3D vs 4D Separation):
      At the algebraic bifurcation point P_alg = (1/20, 97/200, g_10) in
      Omega_cv(Q_{kappa, 1}), proves unconditionally for ALL periods K >= 3:
          P_alg in Omega_{10-cycle}^{(4)}  AND  P_alg notin Omega_{Cycle}^{(3)},
      establishing
          Omega_{Cycle}^{(1)} <= Omega_{Cycle}^{(2)} <= Omega_{Cycle}^{(3)}
          <  Omega_{Cycle}^{(4)} <= Omega_{Cycle}.
      Method:
        (a) Exact Sturm isolation of g_10 + 10^-30 rational interval enclosure;
        (b) Exact interval certification of the 4D 10-cycle on modes {2, 3}/10;
        (c) All-K collapse via 11th-degree P_tot(u) = (u^2 - (3-sqrt(5))/8)^2 R_7(u)
            with exact rational Sturm proof R_7(u) > 0 on [-1, 1];
        (d) Schur-complement rank rigidity via L_A = [+1,+1,+1,-3] and the single
            2-step loop L = [+1, -1]: H = I_2 and ||S||_op < 0.8619 < 1 => d >= 4.

  - Certificate 2 (Main Theorem B -- Sharp 5D vs 6D Separation):
      At the 3-frequency 21-cycle bifurcation point
      P_21 = (kappa_21, 769/1250, 89631/40000) in Omega_cv(Q_{kappa, 1}),
      proves unconditionally for ALL periods K >= 3:
          P_21 in Omega_{21-cycle}^{(6)}  AND  P_21 notin Omega_{Cycle}^{(5)},
      establishing
          Omega_{Cycle}^{(4)} <= Omega_{Cycle}^{(5)}
          <  Omega_{Cycle}^{(6)} <= Omega_{Cycle}.
      Method:
        (a) Exact 10^-30 IVT bracket for kappa_21 from det(M_3(kappa_21)) = 0;
        (b) Exact interval certification of the 6D 21-cycle on modes {3, 4, 5}/21;
        (c) All-K collapse via 26th-degree 6-lag polynomial
            P_tot(u) = prod_{m in {3,4,5}} (u - cos(2*pi*m/21))^2 * R_20(u)
            with exact rational Sturm proof R_20(u) > 0 on [-1, 1];
        (d) Pure equality rigidity via two active zero-sum loops
            L_1 = [+1,+1,+1,+1,-4] and L_2 = [+9,-4,-4,-4,+1,+1,+1]:
            all 5 single-unknown kernels (h = 2, 6, 7, 9, 10) and both 2x2
            determinants (h = 1, 8) are strictly nonzero => H = I_3 and S = 0
            => M^* M = I_6 => d >= 6.

Every arithmetic step uses exact arbitrary-precision `fractions.Fraction`
or rigorous outward-rounded rational intervals `Iv(lo, hi)`. No IEEE-754
floating-point value is ever used in any certification decision.
"""

from fractions import Fraction
from functools import lru_cache
import math
import time


# =============================================================================
# 1. RIGOROUS RATIONAL INTERVAL ARITHMETIC (EXACT FRACTION ENDPOINTS)
# =============================================================================

class Iv:
    """Closed exact rational interval [lo, hi] guaranteeing containment."""
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        if isinstance(lo, Iv):
            assert hi is None
            self.lo = lo.lo
            self.hi = lo.hi
        else:
            lo_f = lo if isinstance(lo, Fraction) else Fraction(lo)
            hi_f = lo_f if hi is None else (hi if isinstance(hi, Fraction) else Fraction(hi))
            if lo_f > hi_f:
                raise ValueError(f"Invalid interval: {float(lo_f)} > {float(hi_f)}")
            self.lo = lo_f
            self.hi = hi_f

    @staticmethod
    def wrap(x):
        return x if isinstance(x, Iv) else Iv(x)

    def width(self):
        return self.hi - self.lo

    def mid(self):
        return (self.lo + self.hi) / 2

    def rad(self):
        return (self.hi - self.lo) / 2

    def __neg__(self):
        return Iv(-self.hi, -self.lo)

    def __add__(self, other):
        o = Iv.wrap(other)
        return Iv(self.lo + o.lo, self.hi + o.hi)

    def __radd__(self, other):
        return Iv.wrap(other) + self

    def __sub__(self, other):
        o = Iv.wrap(other)
        return Iv(self.lo - o.hi, self.hi - o.lo)

    def __rsub__(self, other):
        return Iv.wrap(other) - self

    def __mul__(self, other):
        o = Iv.wrap(other)
        p1 = self.lo * o.lo
        p2 = self.lo * o.hi
        p3 = self.hi * o.lo
        p4 = self.hi * o.hi
        return Iv(min(p1, p2, p3, p4), max(p1, p2, p3, p4))

    def __rmul__(self, other):
        return Iv.wrap(other) * self

    def __truediv__(self, other):
        o = Iv.wrap(other)
        if o.lo <= 0 <= o.hi:
            raise ZeroDivisionError("Interval division by interval containing 0")
        inv = Iv(Fraction(1, 1) / o.hi, Fraction(1, 1) / o.lo)
        return self * inv

    def __rtruediv__(self, other):
        return Iv.wrap(other) / self

    def sq(self):
        """Tighter enclosure of x^2 than self * self when 0 in [lo, hi]."""
        if self.lo >= 0:
            return Iv(self.lo * self.lo, self.hi * self.hi)
        if self.hi <= 0:
            return Iv(self.hi * self.hi, self.lo * self.lo)
        m = max(-self.lo, self.hi)
        return Iv(Fraction(0), m * m)

    def __pow__(self, n):
        assert isinstance(n, int) and n >= 0
        if n == 0:
            return Iv(1)
        if n == 1:
            return self
        if n == 2:
            return self.sq()
        res = Iv(1)
        base = self
        k = n
        while k > 0:
            if k & 1:
                res = res * base
            k >>= 1
            if k > 0:
                base = base.sq()
        return res

    def abs_iv(self):
        if self.lo >= 0:
            return self
        if self.hi <= 0:
            return -self
        return Iv(Fraction(0), max(-self.lo, self.hi))

    def strictly_pos(self):
        return self.lo > 0

    def strictly_neg(self):
        return self.hi < 0

    def trim(self, denom=10**42):
        """Outward-round endpoints to denominator `denom` to curb Fraction swell."""
        # floor(lo * denom) / denom <= lo, ceil(hi * denom) / denom >= hi
        lo_num = (self.lo.numerator * denom) // self.lo.denominator
        hi_num = -((-self.hi.numerator * denom) // self.hi.denominator)
        return Iv(Fraction(lo_num, denom), Fraction(hi_num, denom))

    def fmt(self, digits=10):
        return f"[{float(self.lo):+.{digits}f}, {float(self.hi):+.{digits}f}] (w={float(self.width()):.2e})"


def iv_sqrt_rat(r: Fraction, prec_bits=160) -> Iv:
    """Exact rigorous interval enclosure of sqrt(r) for rational r > 0."""
    assert r > 0
    # Compute integer sqrt of scaled numerator/denominator
    scale = 1 << prec_bits
    # floor(sqrt(r) * scale) = isqrt(floor(r * scale^2))
    num = (r.numerator * scale * scale) // r.denominator
    s_lo = math.isqrt(num)
    # Verify exact lower and upper bounds
    lo = Fraction(s_lo, scale)
    hi = Fraction(s_lo + 2, scale)
    while lo * lo > r:
        lo -= Fraction(1, scale)
    while hi * hi < r:
        hi += Fraction(1, scale)
    assert lo * lo <= r <= hi * hi
    return Iv(lo, hi)


def iv_sqrt(x: Iv, prec_bits=160) -> Iv:
    """Rigorous enclosure of sqrt([lo, hi]) for lo >= 0."""
    assert x.lo >= 0
    lo_iv = Iv(0) if x.lo == 0 else iv_sqrt_rat(x.lo, prec_bits)
    hi_iv = Iv(0) if x.hi == 0 else iv_sqrt_rat(x.hi, prec_bits)
    return Iv(lo_iv.lo, hi_iv.hi)


def _iv_arctan_inv_int(m: int, terms: int) -> Iv:
    """Rigorous alternating Taylor bracket for arctan(1/m), integer m >= 2."""
    # arctan(1/m) = sum_{k=0}^inf (-1)^k / ((2k+1) m^{2k+1})
    # Alternating, strictly decreasing terms => consecutive partial sums bracket exact value.
    s = Fraction(0)
    m2 = m * m
    p = m
    for k in range(terms):
        term = Fraction(1, (2 * k + 1) * p)
        s = s + term if (k % 2 == 0) else s - term
        p *= m2
    nxt = Fraction(1, (2 * terms + 1) * p)
    s_next = s + nxt if (terms % 2 == 0) else s - nxt
    return Iv(min(s, s_next), max(s, s_next))


def iv_pi(terms=35) -> Iv:
    """Rigorous rational interval for pi via Machin's identity."""
    # pi = 16*arctan(1/5) - 4*arctan(1/239)
    a5 = _iv_arctan_inv_int(5, terms)
    a239 = _iv_arctan_inv_int(239, max(12, terms // 2))
    return (Iv(16) * a5 - Iv(4) * a239).trim(10**45)


PI_IV = iv_pi(38)


def _iv_cos_sin_first_quadrant(theta: Iv, terms=26):
    """Rigorous Taylor enclosure for cos(theta), sin(theta) with 0 <= theta <= pi/2."""
    assert theta.lo >= 0 and theta.hi <= PI_IV.lo / 2
    # On [0, pi/2], cos is decreasing and sin is increasing!
    # Therefore:
    #   cos([a, b]) = [cos(b), cos(a)]
    #   sin([a, b]) = [sin(a), sin(b)]
    # And for each scalar x in [0, pi/2], Taylor series of cos(x), sin(x) are
    # alternating with strictly decreasing magnitudes once 2k >= 2 > pi/2!
    def cos_point(x: Fraction) -> Iv:
        s = Fraction(0)
        x2 = x * x
        num = Fraction(1)
        den = 1
        for k in range(terms):
            term = num / den
            s = s + term if (k % 2 == 0) else s - term
            num *= x2
            den *= (2 * k + 1) * (2 * k + 2)
        nxt = num / den
        s2 = s + nxt if (terms % 2 == 0) else s - nxt
        return Iv(min(s, s2), max(s, s2))

    def sin_point(x: Fraction) -> Iv:
        s = Fraction(0)
        x2 = x * x
        num = x
        den = 1
        for k in range(terms):
            term = num / den
            s = s + term if (k % 2 == 0) else s - term
            num *= x2
            den *= (2 * k + 2) * (2 * k + 3)
        nxt = num / den
        s2 = s + nxt if (terms % 2 == 0) else s - nxt
        return Iv(min(s, s2), max(s, s2))

    c_lo = cos_point(theta.hi).lo
    c_hi = cos_point(theta.lo).hi
    s_lo = sin_point(theta.lo).lo
    s_hi = sin_point(theta.hi).hi
    return Iv(c_lo, c_hi).trim(10**42), Iv(s_lo, s_hi).trim(10**42)


@lru_cache(maxsize=None)
def iv_cos_sin_2pi_rat(m: int, K: int):
    """Rigorous rational intervals for cos(2*pi*m/K) and sin(2*pi*m/K)."""
    m = m % K
    if m == 0:
        return Iv(1), Iv(0)
    if 2 * m == K:
        return Iv(-1), Iv(0)
    if 4 * m == K:
        return Iv(0), Iv(1)
    if 4 * m == 3 * K:
        return Iv(0), Iv(-1)
    # Reduce 2*m/K in (0, 2) to first quadrant [0, 1/2] of pi
    r = Fraction(2 * m, K)  # angle = r * pi, r in (0, 2)
    if r < Fraction(1, 2):
        c, s = _iv_cos_sin_first_quadrant(Iv(r) * PI_IV)
        return c, s
    elif r < 1:
        c, s = _iv_cos_sin_first_quadrant(Iv(1 - r) * PI_IV)
        return -c, s
    elif r < Fraction(3, 2):
        c, s = _iv_cos_sin_first_quadrant(Iv(r - 1) * PI_IV)
        return -c, -s
    else:
        c, s = _iv_cos_sin_first_quadrant(Iv(2 - r) * PI_IV)
        return c, -s


class CIv:
    """Complex rational interval re + i*im."""
    __slots__ = ("re", "im")

    def __init__(self, re, im=0):
        self.re = Iv.wrap(re)
        self.im = Iv.wrap(im)

    @staticmethod
    def wrap(z):
        return z if isinstance(z, CIv) else CIv(z, 0)

    def conj(self):
        return CIv(self.re, -self.im)

    def __neg__(self):
        return CIv(-self.re, -self.im)

    def __add__(self, other):
        o = CIv.wrap(other)
        return CIv(self.re + o.re, self.im + o.im)

    def __sub__(self, other):
        o = CIv.wrap(other)
        return CIv(self.re - o.re, self.im - o.im)

    def __mul__(self, other):
        o = CIv.wrap(other)
        return CIv(
            self.re * o.re - self.im * o.im,
            self.re * o.im + self.im * o.re,
        )

    def __truediv__(self, other):
        o = CIv.wrap(other)
        d = o.abs_sq()
        num = self * o.conj()
        return CIv(num.re / d, num.im / d)

    def abs_sq(self) -> Iv:
        return self.re.sq() + self.im.sq()

    def abs_iv(self) -> Iv:
        return iv_sqrt(self.abs_sq())

    def trim(self, denom=10**42):
        return CIv(self.re.trim(denom), self.im.trim(denom))


# =============================================================================
# 2. EXACT RATIONAL POLYNOMIALS & EXACT STURM ROOT ISOLATION OVER Q[u]
# =============================================================================

def poly_strip(p):
    p = list(p)
    while len(p) > 1 and p[-1] == 0:
        p.pop()
    return p


def poly_add(a, b):
    n = max(len(a), len(b))
    res = [Fraction(0)] * n
    for i, c in enumerate(a):
        res[i] += c
    for i, c in enumerate(b):
        res[i] += c
    return poly_strip(res)


def poly_sub(a, b):
    return poly_add(a, [-c for c in b])


def poly_scale(a, s):
    return poly_strip([c * s for c in a])


def poly_mul(a, b):
    res = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, ca in enumerate(a):
        if ca == 0:
            continue
        for j, cb in enumerate(b):
            res[i + j] += ca * cb
    return poly_strip(res)


def poly_eval(p, x: Fraction) -> Fraction:
    res = Fraction(0)
    for c in reversed(p):
        res = res * x + c
    return res


def poly_deriv(p):
    if len(p) <= 1:
        return [Fraction(0)]
    return poly_strip([p[i] * i for i in range(1, len(p))])


def poly_primitive_pos(p):
    """Scale nonzero p in Q[u] by a STRICTLY POSITIVE rational to get primitive Z[u]."""
    p = poly_strip(p)
    if len(p) == 1 and p[0] == 0:
        return p
    lcm_den = 1
    for c in p:
        lcm_den = lcm_den * c.denominator // math.gcd(lcm_den, c.denominator)
    ints = [c.numerator * (lcm_den // c.denominator) for c in p]
    g = 0
    for v in ints:
        g = math.gcd(g, abs(v))
    if g == 0:
        return [Fraction(0)]
    return [Fraction(v // g, 1) for v in ints]


def poly_divmod(a, b):
    a = poly_strip(a)
    b = poly_strip(b)
    if len(b) == 1 and b[0] == 0:
        raise ZeroDivisionError("Polynomial division by zero")
    if len(a) < len(b):
        return [Fraction(0)], a
    q = [Fraction(0)] * (len(a) - len(b) + 1)
    while len(a) >= len(b) and not (len(a) == 1 and a[0] == 0):
        coef = a[-1] / b[-1]
        deg = len(a) - len(b)
        q[deg] = coef
        for i in range(len(b)):
            a[deg + i] -= coef * b[i]
        a = poly_strip(a)
    return poly_strip(q), a


def poly_gcd(a, b):
    a = poly_primitive_pos(a)
    b = poly_primitive_pos(b)
    while not (len(b) == 1 and b[0] == 0):
        _, r = poly_divmod(a, b)
        a, b = b, poly_primitive_pos(r)
    return a


def sturm_count_roots_half_open(p, a: Fraction, b: Fraction) -> int:
    """
    Exact count of distinct real roots of p in Q[u] on (a, b],
    assuming p(a) != 0 and p(b) != 0. Reduces to square-free part first.
    """
    p = poly_primitive_pos(p)
    assert poly_eval(p, a) != 0 and poly_eval(p, b) != 0, "Sturm endpoints must not be roots"
    dp = poly_deriv(p)
    g = poly_gcd(p, dp)
    if len(g) > 1:
        p_sf, rem = poly_divmod(p, g)
        assert rem == [Fraction(0)]
        p = poly_primitive_pos(p_sf)
        dp = poly_primitive_pos(poly_deriv(p))
    else:
        dp = poly_primitive_pos(dp)

    seq = [p, dp]
    while len(seq[-1]) > 1:
        _, r = poly_divmod(seq[-2], seq[-1])
        if len(r) == 1 and r[0] == 0:
            break
        # Negate remainder and scale by STRICTLY POSITIVE rational to preserve signs!
        seq.append(poly_primitive_pos([-c for c in r]))
    assert len(seq[-1]) == 1 and seq[-1][0] != 0, "Square-free Sturm chain must end in nonzero constant"

    def sign_variations(x: Fraction) -> int:
        signs = []
        for f in seq:
            v = poly_eval(f, x)
            if v > 0:
                signs.append(1)
            elif v < 0:
                signs.append(-1)
        return sum(1 for i in range(len(signs) - 1) if signs[i] != signs[i + 1])

    return sign_variations(a) - sign_variations(b)


def certify_poly_strictly_pos_on_unit_interval(p) -> bool:
    """Exact rational proof that p(u) > 0 for ALL u in [-1, 1]."""
    assert poly_eval(p, Fraction(-1)) > 0
    assert poly_eval(p, Fraction(1)) > 0
    assert poly_eval(p, Fraction(0)) > 0
    n_roots = sturm_count_roots_half_open(p, Fraction(-1), Fraction(1))
    assert n_roots == 0, f"Expected 0 real roots on (-1, 1], found {n_roots}"
    return True


def cheb_T(n: int):
    if n == 0:
        return [Fraction(1)]
    if n == 1:
        return [Fraction(0), Fraction(1)]
    t0, t1 = [Fraction(1)], [Fraction(0), Fraction(1)]
    for _ in range(2, n + 1):
        t2 = poly_sub(poly_mul([Fraction(0), Fraction(2)], t1), t0)
        t0, t1 = t1, t2
    return t1


def cheb_U(n: int):
    if n == 0:
        return [Fraction(1)]
    if n == 1:
        return [Fraction(0), Fraction(2)]
    u0, u1 = [Fraction(1)], [Fraction(0), Fraction(2)]
    for _ in range(2, n + 1):
        u2 = poly_sub(poly_mul([Fraction(0), Fraction(2)], u1), u0)
        u0, u1 = u1, u2
    return u1


def cheb_quot_1_minus_T(ad: int):
    """Exact rational polynomial (1 - T_{|d|}(u)) / (1 - u)."""
    q, rem = poly_divmod(poly_sub([Fraction(1)], cheb_T(ad)), [Fraction(1), Fraction(-1)])
    assert rem == [Fraction(0)]
    return q


def cheb_1_plus_u_U(ad: int):
    """Exact rational polynomial (1 + u) * U_{|d|-1}(u)."""
    return poly_mul([Fraction(1), Fraction(1)], cheb_U(ad - 1))


# =============================================================================
# 3. INTERVAL POLYNOMIALS & LINEAR ALGEBRA HELPERS
# =============================================================================

def iv_poly_eval(coeffs, x: Iv) -> Iv:
    res = Iv(0)
    for c in reversed(coeffs):
        res = res * x + c
    return res


def iv_poly_deriv(coeffs):
    if len(coeffs) <= 1:
        return [Iv(0)]
    return [coeffs[i] * Iv(i) for i in range(1, len(coeffs))]


def iv_poly_mul(a, b):
    res = [Iv(0)] * (len(a) + len(b) - 1)
    for i, ca in enumerate(a):
        for j, cb in enumerate(b):
            res[i + j] = res[i + j] + ca * cb
    return [c.trim() for c in res]


def iv_poly_add(a, b):
    n = max(len(a), len(b))
    res = [Iv(0)] * n
    for i, c in enumerate(a):
        res[i] = res[i] + c
    for i, c in enumerate(b):
        res[i] = res[i] + c
    return [c.trim() for c in res]


def iv_poly_scale(a, s: Iv):
    return [(c * s).trim() for c in a]


def iv_poly_exact_quotient(P_coeffs, D_coeffs):
    """
    Given interval polynomial P(u) known algebraically to be EXACTLY divisible
    by monic/nonzero-leading D(u), compute interval enclosure of R(u) = P(u)/D(u)
    via top-down polynomial long division (exact formula for quotient coefficients).
    """
    a = list(P_coeffs)
    deg_a = len(a) - 1
    deg_d = len(D_coeffs) - 1
    assert deg_a >= deg_d
    q = [Iv(0)] * (deg_a - deg_d + 1)
    lead_d = D_coeffs[-1]
    for deg in range(deg_a - deg_d, -1, -1):
        coef = (a[deg + deg_d] / lead_d).trim()
        q[deg] = coef
        for i in range(deg_d + 1):
            a[deg + i] = (a[deg + i] - coef * D_coeffs[i]).trim()
    rem = a[:deg_d]
    return q, rem


def iv_linear_solve(A, b):
    """
    Rigorous interval Gaussian elimination with partial pivoting (using midpoints
    ONLY to choose pivot index, then performing 100% rigorous interval ops).
    Raises ZeroDivisionError if any pivot interval contains 0 -> certifies nonsingularity!
    """
    n = len(b)
    M = [[Iv.wrap(A[i][j]) for j in range(n)] + [Iv.wrap(b[i])] for i in range(n)]
    for col in range(n):
        # Choose pivot row with largest midpoint magnitude
        piv = max(range(col, n), key=lambda r: abs(M[r][col].mid()))
        M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        if pv.lo <= 0 <= pv.hi:
            raise ZeroDivisionError(f"Interval pivot contains 0 at col {col}: {pv.fmt()}")
        for r in range(col + 1, n):
            fac = (M[r][col] / pv).trim()
            M[r][col] = Iv(0)
            for c in range(col + 1, n + 1):
                M[r][c] = (M[r][c] - fac * M[col][c]).trim()
    x = [Iv(0)] * n
    for r in range(n - 1, -1, -1):
        s = M[r][n]
        for c in range(r + 1, n):
            s = (s - M[r][c] * x[c]).trim()
        x[r] = (s / M[r][r]).trim()
    return x


def certify_iv_poly_pos_via_sturm(R_iv, round_denom=10**6) -> Fraction:
    """
    Given an interval polynomial R_iv(u) = sum_{k=0}^m R_iv[k] u^k, construct
    an exact rational polynomial R_low(u) = R_tilde(u) - Delta_R in Q[u]
    satisfying R(u) >= R_low(u) for ALL u in [-1, 1], and prove R_low(u) > 0
    on [-1, 1] by exact rational Sturm root counting!
    Returns a certified rational lower bound on min_{[-1,1]} R(u) (evaluated at
    endpoints/0 check; strict positivity > 0 is certified by Sturm).
    """
    R_tilde = []
    Delta = Fraction(0)
    for iv in R_iv:
        m = iv.mid()
        # Round midpoint to small denominator `round_denom` for fast exact Sturm
        r_num = (m.numerator * round_denom + m.denominator // 2) // m.denominator
        r_hat = Fraction(r_num, round_denom)
        R_tilde.append(r_hat)
        Delta += max(abs(r_hat - iv.lo), abs(r_hat - iv.hi))
    R_low = list(R_tilde)
    R_low[0] -= Delta
    certify_poly_strictly_pos_on_unit_interval(R_low)
    return Delta


# =============================================================================
# 4. HEAVY-BALL EXACT KERNELS P_d(u), M(f), phi(f, d), AND LOOP KERNELS K_{m,n}
# =============================================================================

def hb_A_poly_rat(kap: Fraction, bet: Fraction, gam: Fraction):
    den = (1 - kap) * gam
    p = [(1 + bet - kap * gam) / den, -(1 + bet) / den]
    one_minus_p = poly_sub([Fraction(1)], p)
    q_sq = poly_scale([Fraction(1), Fraction(0), Fraction(-1)], (1 - bet) ** 2 / (den * den))
    return poly_sub(poly_mul(p, one_minus_p), q_sq)


def hb_P_d_poly_rat(d: int, kap: Fraction, bet: Fraction, gam: Fraction):
    assert d != 0
    den = (1 - kap) * gam
    A = hb_A_poly_rat(kap, bet, gam)
    ad = abs(d)
    sgn = Fraction(1 if d > 0 else -1)
    t1 = poly_mul([-c for c in A], cheb_quot_1_minus_T(ad))
    t2 = poly_scale(cheb_1_plus_u_U(ad), sgn * (1 - bet) / den)
    return poly_add(t1, t2)


def hb_A_poly_iv(kap: Iv, bet: Iv, gam: Iv):
    den = (Iv(1) - kap) * gam
    p = [((Iv(1) + bet - kap * gam) / den).trim(), (-(Iv(1) + bet) / den).trim()]
    one_minus_p = [Iv(1) - p[0], -p[1]]
    c_q = ((Iv(1) - bet).sq() / den.sq()).trim()
    q_sq = [c_q, Iv(0), -c_q]
    return iv_poly_add(iv_poly_mul(p, one_minus_p), [-c for c in q_sq])


def hb_P_d_poly_iv(d: int, kap: Iv, bet: Iv, gam: Iv):
    assert d != 0
    den = (Iv(1) - kap) * gam
    A = hb_A_poly_iv(kap, bet, gam)
    ad = abs(d)
    sgn = Iv(1 if d > 0 else -1)
    q_rat = [Iv(c) for c in cheb_quot_1_minus_T(ad)]
    u_rat = [Iv(c) for c in cheb_1_plus_u_U(ad)]
    t1 = iv_poly_mul([-c for c in A], q_rat)
    t2 = iv_poly_scale(u_rat, (sgn * (Iv(1) - bet) / den).trim())
    return iv_poly_add(t1, t2)


def hb_M_iv(m: int, K: int, kap: Iv, bet: Iv, gam: Iv) -> CIv:
    """Exact interval M(m/K) = p(m/K) - i*q(m/K)."""
    c, s = iv_cos_sin_2pi_rat(m, K)
    den = (Iv(1) - kap) * gam
    p = ((Iv(1) + bet - kap * gam) - (Iv(1) + bet) * c) / den
    q = ((Iv(1) - bet) * s) / den
    return CIv(p, -q).trim()


def hb_phi_iv(m: int, K: int, d: int, kap: Iv, bet: Iv, gam: Iv) -> Iv:
    """Exact interval phi(m/K, d) = A*(cos(2*pi*m*d/K) - 1) + q*sin(2*pi*m*d/K)."""
    M = hb_M_iv(m, K, kap, bet, gam)
    p = M.re
    q = -M.im
    A = p * (Iv(1) - p) - q.sq()
    cd, sd = iv_cos_sin_2pi_rat(m * d, K)
    return (A * (cd - Iv(1)) + q * sd).trim()


def hb_loop_kernel_iv(m: int, n: int, K: int, steps, Ms_cache, w_cache) -> CIv:
    """
    Exact interval loop kernel sum_{j=0}^{r-1} K_{m,n}(S_j, d_j) from Lemma 1(2):
      K_{m,n}(a, d) = 1/2 * [ conj(M_m)(1 - M_n)(w^{-nd} - 1)
                            + M_n(1 - conj(M_m))(w^{md} - 1) ] * w^{(n-m)(a+d)}.
    """
    assert sum(steps) == 0, "Loop must be Z-zero-sum"
    Mm_conj = Ms_cache[m % K].conj()
    Mn = Ms_cache[n % K]
    c1 = Mm_conj * (CIv(1, 0) - Mn)
    c2 = Mn * (CIv(1, 0) - Mm_conj)
    half = CIv(Fraction(1, 2), 0)
    S = 0
    tot = CIv(0, 0)
    for d in steps:
        b = S + d
        w_nd = w_cache[(-n * d) % K]
        w_md = w_cache[(m * d) % K]
        w_hb = w_cache[((n - m) * b) % K]
        term = half * (c1 * (w_nd - CIv(1, 0)) + c2 * (w_md - CIv(1, 0))) * w_hb
        tot = (tot + term).trim()
        S = b
    return tot


def certify_schur_cohn(kap: Iv, bet: Iv, gam: Iv, label: str):
    """Verify (kap, bet, gam) strictly inside Omega_cv(Q_{kappa, 1})."""
    assert kap.lo > 0 and kap.hi < 1, f"{label}: kappa not in (0,1)"
    assert bet.lo > -1 and bet.hi < 1, f"{label}: beta not in (-1,1)"
    assert gam.lo > 0 and (Iv(2) * (Iv(1) + bet) - gam).strictly_pos(), (
        f"{label}: gamma not in (0, 2(1+beta))"
    )


# =============================================================================
# CERTIFICATE 0: THEOREM 1(3) (EXACT RATIONAL OZF CERTIFICATE AT P_cv)
# =============================================================================

def certify_theorem_1_3():
    print("=" * 78)
    print("CERTIFICATE 0: Theorem 1(3) -- Exact Rational OZF Certificate at P_cv")
    print("=" * 78)
    kap = Fraction(1, 20)
    bet = Fraction(97, 200)
    gam = Fraction(261723, 100000)
    certify_schur_cohn(Iv(kap), Iv(bet), Iv(gam), "P_cv")

    weights = {
        -9: Fraction(267, 100000),
        -3: Fraction(19201, 100000),
        1: Fraction(80397, 100000),
        10: Fraction(135, 100000),
    }
    assert sum(weights.values()) == 1
    P_cv = [Fraction(0)]
    for d, w in weights.items():
        P_cv = poly_add(P_cv, poly_scale(hb_P_d_poly_rat(d, kap, bet, gam), w))

    assert len(P_cv) - 1 == 11, f"Expected deg 11, got {len(P_cv)-1}"
    # Certify P_cv(u) > 534 / 10^9 on ALL of [-1, 1] via exact rational Sturm!
    eps_cert = Fraction(534, 10**9)
    P_shifted = poly_sub(P_cv, [eps_cert])
    certify_poly_strictly_pos_on_unit_interval(P_shifted)
    print(f"  [PASS] P_cv = (1/20, 97/200, 261723/100000) strictly in Omega_cv(Q_{{kappa,1}})")
    print(f"  [PASS] deg(P_cv) = 11, exact Sturm certifies P_cv(u) > 5.34e-7 on ALL of [-1, 1]")
    print(f"         P_cv(-1) = {float(poly_eval(P_cv, Fraction(-1))):.8f}, "
          f"P_cv(1) = {float(poly_eval(P_cv, Fraction(1))):.8f}")


# =============================================================================
# CERTIFICATE 1: MAIN THEOREM A -- SHARP 3D vs 4D SEPARATION AT P_alg
# =============================================================================

def certify_main_theorem_A():
    print("\n" + "=" * 78)
    print("CERTIFICATE 1: Main Theorem A -- Sharp 3D vs 4D Separation at P_alg")
    print("               Proves: Omega_{Cycle}^{(3)} < Omega_{Cycle}^{(4)}")
    print("=" * 78)
    kap = Fraction(1, 20)
    bet = Fraction(97, 200)
    K = 10

    # --- Step 1: Exact Sturm isolation of g_10 in [261/100, 262/100] & 10^-30 bracket ---
    A4 = [Fraction(-940900000), Fraction(-2977927760), Fraction(1573416900),
          Fraction(-144310000), Fraction(2000000)]
    B4 = [Fraction(-1876709281), Fraction(4039678895), Fraction(-1552885450),
          Fraction(124740000), Fraction(-2000000)]
    M8 = poly_sub(poly_mul(A4, A4), poly_scale(poly_mul(B4, B4), Fraction(5)))
    a_iso, b_iso = Fraction(261, 100), Fraction(262, 100)
    n_roots_M8 = sturm_count_roots_half_open(M8, a_iso, b_iso)
    assert n_roots_M8 == 1, f"Expected 1 root of M8 in [2.61, 2.62], got {n_roots_M8}"

    sqrt5 = iv_sqrt_rat(Fraction(5), prec_bits=180)

    def F_alg_iv(g_val: Fraction) -> Iv:
        return Iv(poly_eval(A4, g_val)) + sqrt5 * Iv(poly_eval(B4, g_val))

    # Bisect exact sign change of F_alg(g) = A4(g) + sqrt(5)*B4(g) to width < 10^-32
    lo, hi = a_iso, b_iso
    v_lo = F_alg_iv(lo)
    v_hi = F_alg_iv(hi)
    assert (v_lo.strictly_pos() and v_hi.strictly_neg()) or (
        v_lo.strictly_neg() and v_hi.strictly_pos()
    )
    for _ in range(110):
        mid = (lo + hi) / 2
        v_mid = F_alg_iv(mid)
        if v_mid.lo <= 0 <= v_mid.hi:
            break
        if (v_lo.strictly_pos() and v_mid.strictly_pos()) or (
            v_lo.strictly_neg() and v_mid.strictly_neg()
        ):
            lo, v_lo = mid, v_mid
        else:
            hi, v_hi = mid, v_mid
    g10 = Iv(lo, hi)
    assert g10.width() < Fraction(1, 10**30)
    certify_schur_cohn(Iv(kap), Iv(bet), g10, "P_alg")
    print(f"  [PASS] Exact Sturm: M_8(g) has unique root g_10 in [2.61, 2.62]")
    print(f"  [PASS] Rigorous IVT enclosure: g_10 in {g10.fmt(15)}")

    # Verify algebraically in exact Q(sqrt(5))[g] arithmetic that
    #   ((1 - kappa) * g)^4 * det10(g) === (A4(g) + sqrt(5) * B4(g)) / 400000000
    # identically for all g, certifying g_* == g_10 symbolically (not merely by IVT).
    def q5_add(x, y):
        return (x[0] + y[0], x[1] + y[1])

    def q5_sub(x, y):
        return (x[0] - y[0], x[1] - y[1])

    def q5_mul(x, y):
        return (x[0] * y[0] + 5 * x[1] * y[1], x[0] * y[1] + x[1] * y[0])

    def q5_scale(x, s):
        return (x[0] * s, x[1] * s)

    def p5_add(p, q):
        n = max(len(p), len(q))
        r = [(Fraction(0), Fraction(0))] * n
        for i, c in enumerate(p):
            r[i] = q5_add(r[i], c)
        for i, c in enumerate(q):
            r[i] = q5_add(r[i], c)
        return r

    def p5_sub(p, q):
        return p5_add(p, [(-c[0], -c[1]) for c in q])

    def p5_mul(p, q):
        r = [(Fraction(0), Fraction(0))] * (len(p) + len(q) - 1)
        for i, cp in enumerate(p):
            for j, cq in enumerate(q):
                r[i + j] = q5_add(r[i + j], q5_mul(cp, cq))
        return r

    def scaled_Pd_in_g_q5(d, u_q5):
        """Exact polynomial ((1-kap)*g)^2 * P_d(u; g) in Q(sqrt(5))[g] for d in {1, -3}."""
        one = (Fraction(1), Fraction(0))
        one_m_u = q5_sub(one, u_q5)
        one_p_u = q5_add(one, u_q5)
        u_sq = q5_mul(u_q5, u_q5)
        w_q5 = q5_scale(one_m_u, 1 + bet)
        p_num = [w_q5, (-kap, Fraction(0))]
        omp_num = [(-w_q5[0], -w_q5[1]), one]
        q2_num = [q5_scale(q5_sub(one, u_sq), (1 - bet) ** 2)]
        A_num = p5_sub(p5_mul(p_num, omp_num), q2_num)
        if d == 1:
            Qd, U_val, sgn = one, one, Fraction(1)
        else:
            assert d == -3
            Qd = q5_add(q5_add(q5_scale(u_sq, Fraction(4)), q5_scale(u_q5, Fraction(4))), one)
            U_val = q5_sub(q5_scale(u_sq, Fraction(4)), one)
            sgn = Fraction(-1)
        t1 = p5_mul([(-c[0], -c[1]) for c in A_num], [Qd])
        lin_coef = q5_scale(q5_mul(one_p_u, U_val), sgn * (1 - bet) * (1 - kap))
        return p5_add(t1, [(Fraction(0), Fraction(0)), lin_coef])

    u2_q5 = (Fraction(-1, 4), Fraction(1, 4))
    u3_q5 = (Fraction(1, 4), Fraction(-1, 4))
    det10_poly_q5 = p5_sub(
        p5_mul(scaled_Pd_in_g_q5(1, u2_q5), scaled_Pd_in_g_q5(-3, u3_q5)),
        p5_mul(scaled_Pd_in_g_q5(1, u3_q5), scaled_Pd_in_g_q5(-3, u2_q5)),
    )
    assert len(det10_poly_q5) == 5
    scale_exact = Fraction(1, 400000000)
    for k in range(5):
        assert det10_poly_q5[k] == (A4[k] * scale_exact, B4[k] * scale_exact), (
            f"Symbolic Q(sqrt(5))[g] identity failed at g^{k}: {det10_poly_q5[k]}"
        )

    # Also cross-check opposite signs of det10 across g10 interval endpoints:
    u2 = (sqrt5 - Iv(1)) / Iv(4)
    u3 = -u2
    def det10_at(g_rat: Fraction) -> Iv:
        p1 = hb_P_d_poly_iv(1, Iv(kap), Iv(bet), Iv(g_rat))
        pm3 = hb_P_d_poly_iv(-3, Iv(kap), Iv(bet), Iv(g_rat))
        return iv_poly_eval(p1, u2) * iv_poly_eval(pm3, u3) - iv_poly_eval(p1, u3) * iv_poly_eval(pm3, u2)
    d_lo, d_hi = det10_at(g10.lo), det10_at(g10.hi)
    assert (d_lo.strictly_pos() and d_hi.strictly_neg()) or (
        d_lo.strictly_neg() and d_hi.strictly_pos()
    ), "Determinant must change sign across g10 bracket!"
    print(f"  [PASS] Exact Q(sqrt(5))[g] identity: ((1-kap)*g)^4 * det10(g) == (A4(g) + sqrt(5)*B4(g)) / 4e8")
    print(f"  [PASS] Active-lag determinant det(P_+1, P_-3 at u2, u3) strictly changes sign across g_10")

    # --- Step 2: Certify existence of 4D 10-cycle at P_alg ---
    phi2 = {d: hb_phi_iv(2, K, d, Iv(kap), Iv(bet), g10) for d in range(-9, 10) if d != 0}
    phi3 = {d: hb_phi_iv(3, K, d, Iv(kap), Iv(bet), g10) for d in range(-9, 10) if d != 0}
    assert phi2[1].strictly_pos() and phi3[1].strictly_neg()
    s2 = (-phi3[1] / (phi2[1] - phi3[1])).trim()
    s3 = (Iv(1) - s2).trim()
    assert s2.strictly_pos() and s3.strictly_pos()
    # By exact det=0 at g_10, mix(1) = mix(7) = 0 identically; certify all other 7 lags < 0!
    for d in [2, 3, 4, 5, 6, 8, 9]:
        mix = s2 * phi2[d] + s3 * phi3[d]
        assert mix.strictly_neg(), f"10-cycle mix at d={d} not strictly negative: {mix.fmt()}"
    print(f"  [PASS] 4D 10-cycle certified: s2* in {s2.fmt(8)}, s3* in {s3.fmt(8)}")
    print(f"         All 7 non-active lags Delta in {{2,3,4,5,6,8,9}} strictly < 0")

    # --- Step 3: All-K collapse via 11th-degree P_tot(u) = (u^2 - (3-sqrt(5))/8)^2 R_7(u) ---
    lags = [-9, -3, 1, 10]
    P_iv = {d: hb_P_d_poly_iv(d, Iv(kap), Iv(bet), g10) for d in lags}
    dP_iv = {d: iv_poly_deriv(P_iv[d]) for d in lags}

    # Exact 3x3 system for (lam_-9, lam_-3, lam_10) with lam_1 = 1:
    # Eq 1: P_tot(u2) = 0  (since P_{-9}(u2)=P_{+1}(u2) and P_{10}(u2)=0, and det=0 with P_{+1}(u2)!=0 => P_tot(u3)=0 automatically!)
    assert iv_poly_eval(P_iv[1], u2).strictly_pos()
    # Eq 2: P_tot'(u2) = 0
    # Eq 3: P_tot'(u3) = 0
    A_sys = [
        [iv_poly_eval(P_iv[-9], u2), iv_poly_eval(P_iv[-3], u2), Iv(0)],
        [iv_poly_eval(dP_iv[-9], u2), iv_poly_eval(dP_iv[-3], u2), iv_poly_eval(dP_iv[10], u2)],
        [iv_poly_eval(dP_iv[-9], u3), iv_poly_eval(dP_iv[-3], u3), iv_poly_eval(dP_iv[10], u3)],
    ]
    b_sys = [
        -iv_poly_eval(P_iv[1], u2),
        -iv_poly_eval(dP_iv[1], u2),
        -iv_poly_eval(dP_iv[1], u3),
    ]
    sol = iv_linear_solve(A_sys, b_sys)
    lam_raw = {-9: sol[0], -3: sol[1], 1: Iv(1), 10: sol[2]}
    lam_sum = lam_raw[-9] + lam_raw[-3] + lam_raw[1] + lam_raw[10]
    lam = {d: (lam_raw[d] / lam_sum).trim() for d in lags}
    for d in lags:
        assert lam[d].strictly_pos(), f"Weight lam_{d} not strictly positive: {lam[d].fmt()}"

    P_tot_iv = [Iv(0)] * 12
    for d in lags:
        P_tot_iv = iv_poly_add(P_tot_iv, iv_poly_scale(P_iv[d], lam[d]))

    # Exact divisor D_4(u) = (u^2 - (3-sqrt(5))/8)^2
    c0 = (Iv(3) - sqrt5) / Iv(8)
    D2 = [-c0, Iv(0), Iv(1)]
    D4 = iv_poly_mul(D2, D2)
    R7_iv, rem7 = iv_poly_exact_quotient(P_tot_iv, D4)
    # Sanity check: remainder intervals must contain 0!
    for r_c in rem7:
        assert r_c.lo <= 0 <= r_c.hi, f"Remainder did not contain 0: {r_c.fmt()}"

    delta_R7 = certify_iv_poly_pos_via_sturm(R7_iv, round_denom=10**6)
    print(f"  [PASS] 11th-deg P_tot(u) = (u^2 - (3-sqrt(5))/8)^2 * R_7(u) certified:")
    print(f"         All 4 weights lam_{{-9,-3,+1,+10}} strictly positive")
    print(f"         Exact rational Sturm certifies R_7(u) > 0 on ALL of [-1, 1] (Delta_R7={float(delta_R7):.2e})")

    # --- Step 4: Schur-complement 3D impossibility (||S||_op < 1 => d_amb >= 4) ---
    Ms = {m: hb_M_iv(m, K, Iv(kap), Iv(bet), g10) for m in range(K)}
    ws = {k: CIv(*iv_cos_sin_2pi_rat(k, K)) for k in range(K)}

    LA = [1, 1, 1, -3]
    L11 = [1, -1]

    # Check non-degeneracy of L_A harmonic kernels: h=1 (alpha1), h=4 (a4, b4), h=5 (alpha5A)
    alpha1 = hb_loop_kernel_iv(2, 3, K, LA, Ms, ws)
    a4A = hb_loop_kernel_iv(8, 2, K, LA, Ms, ws)
    b4A = hb_loop_kernel_iv(3, 7, K, LA, Ms, ws)
    alpha5A = CIv(2, 0) * hb_loop_kernel_iv(2, 7, K, LA, Ms, ws)

    assert alpha1.abs_sq().strictly_pos(), "alpha1 must be nonzero => H = I_2"
    assert a4A.abs_sq().strictly_pos() and b4A.abs_sq().strictly_pos()
    assert alpha5A.abs_sq().strictly_pos()

    # Verify chirality identity Lemma 1(3) on L_A: K_{2,3}==K_{7,8} and K_{2,7}==K_{3,8}
    diff_ch1 = alpha1 - hb_loop_kernel_iv(7, 8, K, LA, Ms, ws)
    diff_ch5 = hb_loop_kernel_iv(2, 7, K, LA, Ms, ws) - hb_loop_kernel_iv(3, 8, K, LA, Ms, ws)
    assert diff_ch1.re.lo <= 0 <= diff_ch1.re.hi and diff_ch1.im.lo <= 0 <= diff_ch1.im.hi
    assert diff_ch5.re.lo <= 0 <= diff_ch5.re.hi and diff_ch5.im.lo <= 0 <= diff_ch5.im.hi

    # From h=4 on L_A: x = k_xy * conj(y), where k_xy = -(b4A / a4A) * (s3 / s2)
    k_xy = -(b4A / a4A) * CIv(s3 / s2, 0)
    abs_k_xy = k_xy.abs_iv()
    assert abs_k_xy.lo > 1  # so max(|x|, |y|) = |k_xy| * |y|

    # From h=5 on L_A: Re(alpha5A * conj(w_c)) = 0 => w_c = t * u_alpha, u_alpha = i * alpha5A / |alpha5A|
    abs_a5A = alpha5A.abs_iv()
    u_alpha = CIv(-alpha5A.im / abs_a5A, alpha5A.re / abs_a5A)

    # Single 2-step zero-sum loop L = [+1, -1]:
    # -g0 = -(s2*(phi2[1]+phi2[-1]) + s3*(phi3[1]+phi3[-1])) > 0
    neg_g0_11 = -(s2 * (phi2[1] + phi2[-1]) + s3 * (phi3[1] + phi3[-1]))
    assert neg_g0_11.strictly_pos()

    a4_11 = hb_loop_kernel_iv(8, 2, K, L11, Ms, ws)
    b4_11 = hb_loop_kernel_iv(3, 7, K, L11, Ms, ws)
    a5_11 = CIv(2, 0) * hb_loop_kernel_iv(2, 7, K, L11, Ms, ws)

    # c_y = a4_11 * (s2/2) * k_xy + b4_11 * (s3/2)
    c_y = a4_11 * CIv(s2 / Iv(2), 0) * k_xy + b4_11 * CIv(s3 / Iv(2), 0)
    # c_t = Re(a5_11 * conj(u_alpha)) * sqrt(s2 * s3)
    c_t = (a5_11 * u_alpha.conj()).re * iv_sqrt(s2 * s3)

    # cos(pi/5) = (1 + sqrt(5)) / 4 EXACTLY!
    cos_pi_5 = (Iv(1) + sqrt5) / Iv(4)
    A_coef = Iv(2) * c_y.abs_iv() * cos_pi_5
    B_coef = c_t.abs_iv()
    assert A_coef.strictly_pos() and B_coef.strictly_pos()

    # Simultaneous bound: A_coef * |y| + B_coef * |t| <= neg_g0_11
    # => ||S||_op <= |k_xy|*|y| + |t| <= neg_g0_11 * max(|k_xy|/A_coef, 1/B_coef)
    ratio1 = (abs_k_xy / A_coef) * neg_g0_11
    ratio2 = (Iv(1) / B_coef) * neg_g0_11
    norm_S_upper = max(ratio1.hi, ratio2.hi)
    assert norm_S_upper < 1, f"Failed to certify ||S||_op < 1: upper={float(norm_S_upper)}"

    print(f"  [PASS] L_A = [+1,+1,+1,-3] certified nonzero kernels:")
    print(f"         |alpha1|  in {alpha1.abs_iv().fmt(6)}  => H = U^* U = I_2")
    print(f"         |k_xy|    in {abs_k_xy.fmt(6)}")
    print(f"  [PASS] Single loop L = [+1, -1] yields:")
    print(f"         A*|y| + B*|t| <= -g0, with A in {A_coef.fmt(6)}, B in {B_coef.fmt(6)}, -g0 in {neg_g0_11.fmt(6)}")
    print(f"  [PASS] CERTIFIED ||S||_op <= {float(norm_S_upper):.10f} < 1")
    print(f"         => I_2 - S^* S > 0 (rank 2) => d_amb >= 2 + 2 = 4  [3D IMPOSSIBLE!]")


# =============================================================================
# CERTIFICATE 2: MAIN THEOREM B -- SHARP 5D vs 6D SEPARATION AT P_21
# =============================================================================

def certify_main_theorem_B():
    print("\n" + "=" * 78)
    print("CERTIFICATE 2: Main Theorem B -- Sharp 5D vs 6D Separation at P_21")
    print("               Proves: Omega_{Cycle}^{(5)} < Omega_{Cycle}^{(6)}")
    print("=" * 78)
    bet = Fraction(769, 1250)       # 0.6152 exact
    gam = Fraction(89631, 40000)    # 2.240775 exact
    K = 21

    # Exact rational intervals for u_m = cos(2*pi*m/21), m in {3, 4, 5}
    u_roots = {m: iv_cos_sin_2pi_rat(m, K)[0] for m in [3, 4, 5]}

    # --- Step 1: Exact 10^-30 IVT bracket for kappa_21 from 3x3 active-lag det = 0 ---
    def det3_at(kap_rat: Fraction) -> Iv:
        # 3x3 matrix of phi(m/21, d) for m in {3,4,5}, d in {1, 9, -4}
        M = [[hb_phi_iv(m, K, d, Iv(kap_rat), Iv(bet), Iv(gam)) for m in [3, 4, 5]]
             for d in [1, 9, -4]]
        return (
            M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1])
            - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
            + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0])
        ).trim()

    lo, hi = Fraction(936, 100000), Fraction(937, 100000)
    v_lo, v_hi = det3_at(lo), det3_at(hi)
    assert (v_lo.strictly_pos() and v_hi.strictly_neg()) or (
        v_lo.strictly_neg() and v_hi.strictly_pos()
    )
    for _ in range(105):
        mid = (lo + hi) / 2
        v_mid = det3_at(mid)
        if v_mid.lo <= 0 <= v_mid.hi:
            break
        if (v_lo.strictly_pos() and v_mid.strictly_pos()) or (
            v_lo.strictly_neg() and v_mid.strictly_neg()
        ):
            lo, v_lo = mid, v_mid
        else:
            hi, v_hi = mid, v_mid
    kap21 = Iv(lo, hi)
    assert kap21.width() < Fraction(1, 10**30)
    certify_schur_cohn(kap21, Iv(bet), Iv(gam), "P_21")
    print(f"  [PASS] Rigorous IVT enclosure of kappa_21 (det M_3 = 0):")
    print(f"         kappa_21 in {kap21.fmt(15)}  (1/kappa_21 ~ {float((Iv(1)/kap21).mid()):.10f})")

    # --- Step 2: Certify existence of 6D 21-cycle on modes {3, 4, 5}/21 ---
    # Solve 2x2 system for (s3, s4) with s5 = 1 using active lags d = 1, 9;
    # exact det(M_3) = 0 guarantees d = -4 (= 17 mod 21) is identically 0 as well!
    phi_all = {
        m: {d: hb_phi_iv(m, K, d, kap21, Iv(bet), Iv(gam)) for d in range(1, K)}
        for m in [3, 4, 5]
    }
    A_s = [
        [phi_all[3][1], phi_all[4][1]],
        [phi_all[3][9], phi_all[4][9]],
    ]
    b_s = [-phi_all[5][1], -phi_all[5][9]]
    # iv_linear_solve also certifies the 2x2 minor is strictly invertible => rank(M_3) = 2 (unique null vector)!
    s34 = iv_linear_solve(A_s, b_s)
    s_raw = {3: s34[0], 4: s34[1], 5: Iv(1)}
    s_tot = s_raw[3] + s_raw[4] + s_raw[5]
    s_star = {m: (s_raw[m] / s_tot).trim() for m in [3, 4, 5]}
    for m in [3, 4, 5]:
        assert s_star[m].strictly_pos(), f"s*_{m} not strictly positive: {s_star[m].fmt()}"

    # Check d = 17 (= -4 mod 21) contains 0 (sanity check) and ALL other 17 lags strictly < 0!
    mix17 = sum((s_star[m] * phi_all[m][17] for m in [3, 4, 5]), Iv(0))
    assert mix17.lo <= 0 <= mix17.hi
    for d in range(1, K):
        if d in (1, 9, 17):
            continue
        mix = sum((s_star[m] * phi_all[m][d] for m in [3, 4, 5]), Iv(0))
        assert mix.strictly_neg(), f"21-cycle mix at d={d} not strictly negative: {mix.fmt()}"
    print(f"  [PASS] 6D 21-cycle certified (rank(M_3) = 2 => unique positive spectrum s*):")
    print(f"         s3* in {s_star[3].fmt(8)}, s4* in {s_star[4].fmt(8)}, s5* in {s_star[5].fmt(8)}")
    print(f"         All 17 non-active lags Delta in {{1..20}}\\{{1,9,17}} strictly < 0")

    # --- Step 3: All-K collapse via 26th-degree 6-lag polynomial ---
    # Lags d in {-25, -12, -4, 1, 9, 21} are congruent mod 21 to {-4, 9, -4, 1, 9, 0}!
    # Hence P_{21}(u_m) = 0, P_{-25}(u_m) = P_{-4}(u_m), P_{-12}(u_m) = P_9(u_m) identically.
    # Because det(M_3(kappa_21)) = 0 and the (3,4) 2x2 minor is nonzero, the value eq at m=5
    # is an EXACT linear combination of the value eqs at m=3, 4!
    # So we solve the 5x5 system (value at m=3,4 + derivative at m=3,4,5) with lam_1 = 1!
    lags = [-25, -12, -4, 1, 9, 21]
    unknown_lags = [-25, -12, -4, 9, 21]
    P_iv = {d: hb_P_d_poly_iv(d, kap21, Iv(bet), Iv(gam)) for d in lags}
    dP_iv = {d: iv_poly_deriv(P_iv[d]) for d in lags}

    A_tan = []
    b_tan = []
    for m in [3, 4]:  # value equations at m=3, 4 (implying m=5 identically at kappa_21)
        um = u_roots[m]
        A_tan.append([iv_poly_eval(P_iv[d], um) for d in unknown_lags])
        b_tan.append(-iv_poly_eval(P_iv[1], um))
    for m in [3, 4, 5]:  # derivative equations at m=3, 4, 5
        um = u_roots[m]
        A_tan.append([iv_poly_eval(dP_iv[d], um) for d in unknown_lags])
        b_tan.append(-iv_poly_eval(dP_iv[1], um))

    sol_lam = iv_linear_solve(A_tan, b_tan)
    lam_raw = {d: sol_lam[i] for i, d in enumerate(unknown_lags)}
    lam_raw[1] = Iv(1)
    lam_sum = sum(lam_raw.values(), Iv(0))
    lam = {d: (lam_raw[d] / lam_sum).trim() for d in lags}
    for d in lags:
        assert lam[d].strictly_pos(), f"Weight lam_{d} not strictly positive: {lam[d].fmt()}"

    # Form degree-26 polynomial P_tot(u) = sum_{d in lags} lam_d P_d(u)
    P_tot_iv = [Iv(0)] * 27
    for d in lags:
        P_tot_iv = iv_poly_add(P_tot_iv, iv_poly_scale(P_iv[d], lam[d]))
    # Sanity check: P_tot(u_5) must contain 0 (exact consequence of det M_3 = 0 and nonzero (3,4)x(1,9) minor)
    val_u5 = iv_poly_eval(P_tot_iv, u_roots[5])
    assert val_u5.lo <= 0 <= val_u5.hi, f"P_tot(u_5) does not contain 0: {val_u5.fmt()}"

    # Exact divisor D_6(u) = prod_{m in {3,4,5}} (u - u_m)^2
    D3 = [Iv(1)]
    for m in [3, 4, 5]:
        D3 = iv_poly_mul(D3, [-u_roots[m], Iv(1)])
    D6 = iv_poly_mul(D3, D3)

    R20_iv, rem20 = iv_poly_exact_quotient(P_tot_iv, D6)
    for r_c in rem20:
        assert r_c.lo <= 0 <= r_c.hi, f"Degree-26 remainder did not contain 0: {r_c.fmt()}"

    delta_R20 = certify_iv_poly_pos_via_sturm(R20_iv, round_denom=10**4)
    print(f"  [PASS] 26th-deg 6-lag P_tot(u) = prod_{{m=3,4,5}}(u - cos(2pi m/21))^2 * R_20(u) certified:")
    for d in lags:
        print(f"         lam_{d:3d} in {lam[d].fmt(10)}")
    print(f"         Exact rational Sturm certifies R_20(u) > 0 on ALL of [-1, 1] (Delta_R20={float(delta_R20):.2e})")

    # --- Step 4: Pure equality rigidity via L_1, L_2 => H = I_3, S = 0 => d_amb >= 6 ---
    Ms = {m: hb_M_iv(m, K, kap21, Iv(bet), Iv(gam)) for m in range(K)}
    ws = {k: CIv(*iv_cos_sin_2pi_rat(k, K)) for k in range(K)}

    L1 = [1, 1, 1, 1, -4]
    L2 = [9, -4, -4, -4, 1, 1, 1]

    # Single-unknown harmonics on L1: h = 2, 6, 7, 9, 10
    singles = [
        ("h=2  (u3^* u5)", (3, 5)),
        ("h=6  (u3^T u3)", (18, 3)),
        ("h=7  (u3^T u4)", (17, 3)),
        ("h=9  (u4^T u5)", (16, 4)),
        ("h=10 (u5^T u5)", (16, 5)),
    ]
    print("  [PASS] Active zero-sum loop L_1 = [+1,+1,+1,+1,-4] single-unknown kernels:")
    for desc, (m, n) in singles:
        kv = hb_loop_kernel_iv(m, n, K, L1, Ms, ws)
        assert kv.abs_sq().strictly_pos(), f"{desc} kernel not strictly nonzero!"
        print(f"         {desc}: |K(L_1)| in {kv.abs_iv().fmt(6)} > 0  => 0")

    # Two-unknown harmonic h = 1 on (L1, L2): unknowns (u3^* u4, u4^* u5)
    k34_1 = hb_loop_kernel_iv(3, 4, K, L1, Ms, ws)
    k45_1 = hb_loop_kernel_iv(4, 5, K, L1, Ms, ws)
    k34_2 = hb_loop_kernel_iv(3, 4, K, L2, Ms, ws)
    k45_2 = hb_loop_kernel_iv(4, 5, K, L2, Ms, ws)
    det_h1 = k34_1 * k45_2 - k45_1 * k34_2
    assert det_h1.abs_sq().strictly_pos(), "det(M_h1) not strictly nonzero!"

    # Two-unknown harmonic h = 8 on (L1, L2): unknowns (u3^T u5 [chiral pair (16,3),(18,5)], u4^T u4 [(17,4)])
    k16_3_1 = hb_loop_kernel_iv(16, 3, K, L1, Ms, ws)
    k18_5_1 = hb_loop_kernel_iv(18, 5, K, L1, Ms, ws)
    # Verify chirality identity K_{16,3} == K_{18,5}
    d_ch = k16_3_1 - k18_5_1
    assert d_ch.re.lo <= 0 <= d_ch.re.hi and d_ch.im.lo <= 0 <= d_ch.im.hi
    k17_4_1 = hb_loop_kernel_iv(17, 4, K, L1, Ms, ws)
    k16_3_2 = hb_loop_kernel_iv(16, 3, K, L2, Ms, ws)
    k17_4_2 = hb_loop_kernel_iv(17, 4, K, L2, Ms, ws)
    det_h8 = (CIv(2, 0) * k16_3_1) * k17_4_2 - k17_4_1 * (CIv(2, 0) * k16_3_2)
    assert det_h8.abs_sq().strictly_pos(), "det(M_h8) not strictly nonzero!"

    print("  [PASS] Active zero-sum loops (L_1, L_2) two-unknown determinants:")
    print(f"         h=1 (u3^* u4, u4^* u5): |det M_h1| in {det_h1.abs_iv().fmt(6)} > 0  => both 0")
    print(f"         h=8 (u3^T u5, u4^T u4): |det M_h8| in {det_h8.abs_iv().fmt(6)} > 0  => both 0")
    print("  [PASS] CERTIFIED H = U^* U = I_3 AND S = U^T U = 0_{3x3}")
    print("         => M^* M = I_6 (rank 6) => d_amb >= 6  [5D IMPOSSIBLE!]")


def main():
    t0 = time.time()
    certify_theorem_1_3()
    certify_main_theorem_A()
    certify_main_theorem_B()
    elapsed = time.time() - t0
    print("\n" + "=" * 78)
    print(f"ALL THREE EXACT ALGEBRAIC CERTIFICATES PASSED IN {elapsed:.2f}s (ZERO FLOATS USED)!")
    print("=" * 78)


if __name__ == "__main__":
    main()
