"""Exact simulation of the maximizing input for a weighted partial
sum of binomial coefficients (Glasby, arXiv:2612.27894).

For omega > 1 and 0 <= r <= m,
    g_{omega,m}(r) = omega^{-r} * sum_{i=0}^r C(m, i),
    s_m(r)          = sum_{i=0}^r C(m, i),
    h_m(r)          = C(m, r) / s_m(r-1)          (r >= 1).
g is strictly unimodal; its maximizing input r_0(omega, m) is the
largest r with h_m(r) >= omega - 1 (Lemma 2.1 of the paper), with
r_0 = 0 when no such r >= 1 exists.  Theorem 1.1:
    floor((m+2)/(omega+1)) <= r_0 <= ceil((m-k(omega))/(omega+1)),
    k(omega) = ceil(omega - 2 - 2/(omega-1)).

Everything here is exact rational arithmetic (fractions.Fraction)
for rational omega; the only floating point is in omega_k table
values and in a clearly-labelled high-precision Decimal recurrence
used to probe very large m.  Standard library only.
"""
from decimal import Decimal, getcontext
from fractions import Fraction
from math import ceil, floor, sqrt

F = Fraction

_rows = {}


def row(m):
    """(binomial row, prefix sums) for m, cached.  Exact integers."""
    if m not in _rows:
        c = [1]
        for i in range(m):
            c.append(c[-1] * (m - i) // (i + 1))
        s, t = [], 0
        for x in c:
            t += x
            s.append(t)
        _rows[m] = (c, s)
    return _rows[m]


def partial_sum(m, r):
    return row(m)[1][r]


def g(omega, m, r):
    """g_{omega,m}(r) as an exact Fraction (omega rational)."""
    return F(partial_sum(m, r), 1) / F(omega) ** r


def h(m, r):
    """h_m(r) = C(m,r)/s_m(r-1), exact Fraction, r >= 1."""
    c, s = row(m)
    return F(c[r], s[r - 1])


def t_ratio(m, r):
    """t(r) = s_m(r+1)/s_m(r) = 1 + h_m(r+1) (Lemma 5.2)."""
    c, s = row(m)
    return F(s[r + 1], s[r])


def r0_bruteforce(omega, m):
    """Maximizing input by direct comparison of g values (last max,
    matching the paper's convention g(r0-1) <= g(r0) > g(r0+1))."""
    omega = F(omega)
    best, br = None, 0
    for r in range(m + 1):
        v = g(omega, m, r)
        if best is None or v >= best:
            best, br = v, r
    return br


def r0(omega, m):
    """Maximizing input via the h_m crossing (Lemma 2.1(b,c)):
    largest r >= 1 with h_m(r) >= omega-1, else 0."""
    omega = F(omega)
    c, s = row(m)
    v = 0
    for r in range(1, m + 1):
        if F(c[r], s[r - 1]) >= omega - 1:
            v = r
        else:
            break
    return v


def k_of(omega):
    """k(omega) = ceil(omega - 2 - 2/(omega-1)), exact for rational."""
    omega = F(omega)
    return ceil(omega - 2 - F(2, 1) / (omega - 1))


def bounds(omega, m):
    """Theorem 1.1 (lower, upper) bounds for r_0(omega, m)."""
    omega = F(omega)
    lo = floor(F(m + 2, 1) / (omega + 1))
    up = ceil(F(m - k_of(omega), 1) / (omega + 1))
    return lo, up


def omega_k(k):
    """omega_k = 1 + (k + sqrt(k^2+8))/2 as a float (Table 1)."""
    return 1 + (k + sqrt(k * k + 8)) / 2


def in_interval_k(omega, k):
    """Exact test of omega_k < omega <= omega_{k+1} for rational
    omega, via Lemma 3.2: equivalent to
    omega-2-2/(omega-1) <= k < omega-1-2/(omega-1)."""
    omega = F(omega)
    return omega - 2 - F(2, 1) / (omega - 1) <= k < \
        omega - 1 - F(2, 1) / (omega - 1)


def a_k(omega, k):
    """a_k(omega) = (omega-1)^2 - k(omega-1) - 2 (>0 iff omega>omega_k)."""
    omega = F(omega)
    return (omega - 1) ** 2 - k * (omega - 1) - 2


def b_k(omega, k):
    return 2 * k * k - (omega - 1) * k + 4 - (omega - 1) ** 2


def m1_m2(omega):
    """The auxiliary thresholds M_1, M_2 of Theorem 4.1 (exact)."""
    omega = F(omega)
    k = k_of(omega)
    m1 = -F(2 * (k + 1), 1) / (omega - 1) - 1
    m2 = b_k(omega, k) / a_k(omega, k)
    return m1, m2


def ratio(m, r):
    """C(m,r)/s_m(r), exact Fraction."""
    c, s = row(m)
    return F(c[r], s[r])


def cf_head(m, r, j):
    """j-th head H_j of the continued fraction (2) in the paper:
    a_i = m-2r+3i, b_i = 2i(r+1-i); (m-r)*ratio(m,r) = a_0 + H_r."""
    val = F(0)
    for i in range(j, 0, -1):
        val = F(2 * i * (r + 1 - i), 1) / (m - 2 * r + 3 * i + val)
    return val


def lemma22_lower(m, r):
    """Lemma 2.2: (m-2r+1)/(m-r+1) < C(m,r)/s_m(r), r <= m/2."""
    return F(m - 2 * r + 1, m - r + 1)


def lemma51_upper(omega, m, r):
    """Lemma 5.1 upper bound (m-2r+2-k)/(m-r+1-k) for C(m,r)/s_m(r),
    valid under (H1) r-1 <= (m-k)/(omega+1) and
    (H2) k < omega-1-2/(omega-1), with k = k(omega)."""
    k = k_of(omega)
    return F(m - 2 * r + 2 - k, m - r + 1 - k)


def lemma51_hypotheses(omega, m, r):
    omega = F(omega)
    k = k_of(omega)
    h1 = F(r - 1, 1) <= F(m - k, 1) / (omega + 1)
    h2 = k < omega - 1 - F(2, 1) / (omega - 1)
    return h1, h2


def identity_lemma53(m, r):
    """Lemma 5.3: r*C(m,r) = (m-2r+2)*s_m(r-1) + 2*sum_{j<r-1} s_m(j).
    Returns (lhs, rhs) as exact integers."""
    c, s = row(m)
    lhs = r * c[r]
    rhs = (m - 2 * r + 2) * s[r - 1] + 2 * sum(s[j] for j in range(r - 1))
    return lhs, rhs


def s_stat(m, r):
    """S = sum_{j=0}^{r-2} s_m(j)/s_m(r-1) from the proof of
    Lemma 5.1 (S < 1/h_m(r) there)."""
    c, s = row(m)
    return sum(F(s[j], s[r - 1]) for j in range(r - 1))


def periodic_e(p, q, m):
    """e(m) = (p+q)*r_0(p/q, m) - q*m.  A formula for r_0 depending
    only on m mod (p+q) (Section 6 claim) is equivalent to e(m)
    being eventually constant on each residue class mod (p+q)."""
    return (p + q) * r0(F(p, q), m) - q * m


def r0_decimal(p, q, m, prec=50):
    """r_0(p/q, m) via the u-recurrence u_1 = 1/m,
    u_{r+1} = (u_r+1)(r+1)/(m-r), where u_r = s_m(r-1)/C(m,r);
    r_0 is the largest r with u_r <= 1/(omega-1).  Decimal with
    `prec` digits; used only for very large m and cross-checked
    against the exact r0 at moderate m in the tests."""
    getcontext().prec = prec
    omega = Decimal(p) / Decimal(q)
    thr = Decimal(1) / (omega - 1)
    if m == 0:
        return 0
    u = Decimal(1) / Decimal(m)
    v = 0
    for r in range(1, m + 1):
        if u <= thr:
            v = r
        else:
            break
        if r < m:
            u = (u + 1) * Decimal(r + 1) / Decimal(m - r)
    return v


def sqrt_bounds(n, digits=12):
    """Rational interval [lo, hi] containing sqrt(n), width 10^-digits,
    via integer square root (for irrational omega checks)."""
    from math import isqrt
    scale = 10 ** digits
    root = isqrt(n * scale * scale)
    return F(root, scale), F(root + 1, scale)


def r0_irrational_bounds(lo, hi, m):
    """r_0(omega, m) for irrational omega in [lo, hi]: r_0 is
    non-increasing in omega (Lemma 2.1(d)), so it lies between
    r_0(hi, m) and r_0(lo, m); equal endpoints pin it exactly."""
    return r0(hi, m), r0(lo, m)
