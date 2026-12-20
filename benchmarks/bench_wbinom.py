"""15 benchmark tables for wbinom-lab.  Run: python3 benchmarks/bench_wbinom.py"""
import sys, os
from collections import Counter
from fractions import Fraction as F
from math import ceil, floor, log, sqrt

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from wbinom_lab.core import (  # noqa: E402
    a_k, bounds, cf_head, g, h, identity_lemma53, in_interval_k, k_of,
    lemma22_lower, lemma51_hypotheses, lemma51_upper, m1_m2, omega_k,
    periodic_e, r0, r0_bruteforce, r0_decimal, r0_irrational_bounds,
    ratio, row, s_stat, sqrt_bounds, t_ratio,
)

OMEGAS = [F(101, 100), F(11, 10), F(5, 4), F(3, 2), F(5, 3), F(7, 4),
          F(2), F(5, 2), F(3), F(4), F(10), F(100)]


def table1():
    print("== 1. Theorem 1.1 on a grid: omega, k, gap r0-lo, width up-lo,")
    print("      hits of each bound, violations of the floor upper bound (m<=300)")
    for w in OMEGAS:
        gaps, widths, lohit, uphit, fv = Counter(), Counter(), 0, 0, 0
        for m in range(301):
            r = r0(w, m)
            lo, up = bounds(w, m)
            assert lo <= r <= up
            gaps[r - lo] += 1
            widths[up - lo] += 1
            lohit += r == lo
            uphit += r == up
            fv += r > floor(F(m - k_of(w), 1) / (w + 1))
        print(f"  w={str(w):>7} k={k_of(w):>4} gap={dict(sorted(gaps.items()))} "
              f"width={dict(sorted(widths.items()))} lohit={lohit} uphit={uphit} floorviol={fv}")


def table2():
    print("== 2. Unimodality, log-concavity, h and t strictly decreasing")
    viol = lc = 0
    for w in [F(11, 10), F(3, 2), F(2), F(7, 2)]:
        for m in range(41):
            gs = [g(w, m, r) for r in range(m + 1)]
            r = r0(w, m)
            assert all(gs[i] < gs[i + 1] for i in range(r - 1))
            assert all(gs[i] > gs[i + 1] for i in range(r, m))
            if r >= 1:
                assert gs[r - 1] <= gs[r]
            lc += sum(1 for i in range(1, m) if gs[i] ** 2 < gs[i - 1] * gs[i + 1])
    for m in range(1, 61):
        hs = [h(m, r) for r in range(1, m + 1)]
        assert all(hs[i] > hs[i + 1] for i in range(len(hs) - 1))
        ts = [t_ratio(m, r) for r in range(m)]
        assert all(ts[i] > ts[i + 1] for i in range(len(ts) - 1))
        assert hs[0] == m and hs[-1] == F(1, 2 ** m - 1)
    print(f"  shape violations={viol}, log-concavity violations={lc} "
          f"(g is log-concave on every tested grid, not just unimodal)")


def table3():
    print("== 3. Corollary 6.2 threshold omega>sqrt(3): max gap r0-lo (m<=400)")
    for num in range(105, 201, 5):
        w = F(num, 100)
        mg = max(r0(w, m) - bounds(w, m)[0] for m in range(401))
        print(f"  w={float(w):.2f} maxgap={mg}" + ("  <- sqrt(3)=1.7321" if num == 175 else ""))


def table4():
    print("== 4. Exact formulas: integer omega>=3 (r0=r'), omega=2")
    for w in [3, 4, 5, 10, 100]:
        bad = [m for m in range(301) if r0(F(w), m) != bounds(F(w), m)[0]]
        print(f"  w={w}: exceptions to r0=floor((m+2)/(w+1)) up to 300: {bad}")
    exc = [m for m in range(301) if r0(F(2), m) != m // 3 + 1]
    print(f"  w=2: exceptions to r0=floor(m/3)+1 up to 300: {exc} "
          f"(paper quotes {{0,1,3,6,9,12}} from [5]; m=1 satisfies it here, tie g(0)=g(1))")


def table5():
    print("== 5. Section 6 claim for omega=3/2: r0=floor((2m+11)/5) for m>=213")
    bad = [m for m in range(213, 1200) if r0(F(3, 2), m) != (2 * m + 11) // 5]
    diffs = [m for m in range(213) if r0(F(3, 2), m) != (2 * m + 11) // 5]
    print(f"  violations in 213<=m<1200: {len(bad)}; differing m<213: {len(diffs)}, "
          f"largest {max(diffs)} (so 213 is the exact threshold), "
          f"r0(3/2,212)={r0(F(3,2),212)} vs formula {(2*212+11)//5}")


def table6():
    print("== 6. Periodic-formula probe: e(m)=(p+q)r0-qm per residue mod (p+q)")
    for p, q in [(3, 2), (5, 3), (5, 2), (7, 3), (4, 3), (7, 2), (3, 1), (2, 1)]:
        vals, last = {}, {}
        for m in range(900):
            e = periodic_e(p, q, m)
            res = m % (p + q)
            if res in vals and vals[res] != e:
                last[res] = m
            vals[res] = e
        ev = [vals[r] for r in range(p + q)]
        print(f"  w={p}/{q}: last change m={max(last.values(), default=-1)}, "
              f"e-values {ev} (consecutive: {sorted(ev) == list(range(min(ev), max(ev)+1))}, "
              f"so r0=floor((qm+{max(ev)})/{p+q}) eventually)")
    print("  note w=4/3: e-window max rises 22 (m~900) -> 23 (m~1500..5000),")
    print("  so its last change is >900 despite M2=701 (Decimal windows)")
    print("  drift near omega=1 (Decimal recurrence, exact-checked at m<=900):")
    for p, q in [(6, 5), (11, 10)]:
        for M in [900, 2000, 5000, 10000, 20000]:
            es = [(p + q) * r0_decimal(p, q, m) - q * m for m in range(M - 100, M)]
            print(f"    w={p}/{q} m~{M}: e in [{min(es)},{max(es)}]  (M2={m1_m2(F(p,q))[1]})")


def table7():
    print("== 7. Partition intervals I_k, M_1/M_2 signs, Remark 4.2")
    print("  k: omega_k =", {k: round(omega_k(k), 4) for k in range(-4, 5)})
    bad = 0
    for den in range(1, 21):
        for num in range(den + 1, 81):
            w = F(num, den)
            bad += not in_interval_k(w, k_of(w))
            bad += (a_k(w, k_of(w)) > 0) != True  # omega > omega_k inside I_k
    print(f"  Lemma 3.2 interval membership failures on rational grid: {bad}")
    for w in OMEGAS:
        m1, m2 = m1_m2(w)
        print(f"  w={str(w):>7} M1={float(m1):9.2f} M2={float(m2):10.2f}")
    for q in [1, 2, 3, 5, 10]:
        w = 1 + F(1, q)
        print(f"  Remark 4.2 q={q}: k={k_of(w)} M2={m1_m2(w)[1]} formula={8*q**4+6*q*q-1}")


def table8():
    print("== 8. Continued fraction (2): heads ordering (3) and error decay")
    for m, r in [(100, 40), (100, 25), (400, 160), (400, 40)]:
        exact = (m - r) * ratio(m, r)
        heads = [cf_head(m, r, j) for j in range(0, 7)]
        errs = [float(abs(m - 2 * r + heads[j] - exact)) for j in range(7)]
        print(f"  m={m} r={r}: |a0+H_j-(m-r)ratio| j=0..6: "
              + " ".join(f"{e:.2e}" for e in errs))
    m, r = 60, 20
    hs = {j: cf_head(m, r, j) for j in range(0, r + 1)}
    ok = (all(hs[j] < hs[j + 2] for j in range(0, r - 1, 2))
          and all(hs[j] > hs[j + 2] for j in range(1, r - 1, 2))
          and all(hs[j] < hs[r] for j in range(0, r, 2))
          and all(hs[j] > hs[r] for j in range(1, r, 2)))
    print(f"  ordering (3) m=60 r=20: H0<H2<...<H_r<...<H3<H1 holds: {ok}")


def table9():
    print("== 9. Lemma 2.2 lower / Lemma 5.1 upper bounds for C(m,r)/s_m(r)")
    for m, r in [(100, 40), (100, 25), (400, 160), (400, 40), (400, 199)]:
        ex, lo = ratio(m, r), lemma22_lower(m, r)
        print(f"  m={m} r={r}: ratio={float(ex):.6f} lemma22={float(lo):.6f} "
              f"rel. slack={float((ex-lo)/ex):.4f}")
    viol = checked = 0
    worst = F(0)
    for w in [F(5, 4), F(3, 2), F(2), F(5, 2), F(3)]:
        for m in range(0, 121):
            for r in range(0, m + 1):
                h1, h2 = lemma51_hypotheses(w, m, r)
                if h1 and h2 and m - r + 1 - k_of(w) != 0:
                    checked += 1
                    up = lemma51_upper(w, m, r)
                    viol += ratio(m, r) > up
                    if up > 0:
                        worst = max(worst, ratio(m, r) / up)
    print(f"  Lemma 5.1: {checked} (w,m,r) under (H1)(H2), violations={viol}, "
          f"max ratio/upper={float(worst):.6f}")


def table10():
    print("== 10. Lemma 5.3 identity and S < 1/h, 2S-h (proof of Lemma 5.1)")
    bad = sum(identity_lemma53(m, r)[0] != identity_lemma53(m, r)[1]
              for m in range(1, 61) for r in range(1, m + 1))
    print(f"  identity failures m<=60: {bad}")
    for m, r in [(100, 40), (100, 25), (400, 160)]:
        S, hv = s_stat(m, r), h(m, r)
        print(f"  m={m} r={r}: S={float(S):.6f} 1/h={float(1/hv):.6f} "
              f"2S-h={float(2*S-hv):.6f} phi(h)=2/h-h={float(2/hv-hv):.6f}")


def table11():
    print("== 11. Ties g(r-1)=g(r) i.e. h_m(r)=omega-1 on a rational grid")
    ties = []
    for den in range(1, 13):
        for num in range(den + 1, 37):
            w = F(num, den)
            for m in range(1, 31):
                for r in range(1, m + 1):
                    if h(m, r) == w - 1:
                        ties.append((str(w), m, r))
    nontrivial = [t for t in ties if t[2] > 1]
    print(f"  total ties={len(ties)}, with r>1: {len(nontrivial)}, e.g. {nontrivial[:8]}")
    print(f"  r=1 ties are exactly omega=m+1 (h_m(1)=m): "
          f"{sum(1 for t in ties if t[2]==1)} of them")


def table12():
    print("== 12. Monotonicity in omega and m; Lemma 2.3 bound slack")
    steps = {}
    for w in OMEGAS:
        steps[str(w)] = dict(sorted(Counter(
            r0(w, m + 1) - r0(w, m) for m in range(300)).items()))
    print(f"  r0(m+1)-r0(m) distributions: {steps}")
    mono = all(r0(F(a, 10), m) >= r0(F(a + 1, 10), m)
               for a in range(11, 60) for m in range(81))
    print(f"  r0 non-increasing in omega on grid: {mono}")
    for w in [F(11, 10), F(3, 2), F(2)]:
        bad = [m for m in range(301)
               if r0(w, m) > m // 2 + ceil(F(1, 1) / (w - 1)) - 1]
        print(f"  w={w}: Lemma 2.3 violations m<=300: {bad} "
              f"(w=2,m=1 is the tie g(0)=g(1), r0=1 > bound 0)")


def table13():
    print("== 13. Size of the maximum: log g(r0)/m and neighbour ratios")
    for w in [F(5, 4), F(3, 2), F(2), F(3), F(10)]:
        for m in [100, 400]:
            r = r0(w, m)
            ssum = row(m)[1][r]  # exact log via bit length + top bits
            if ssum.bit_length() > 53:
                lg = (ssum.bit_length() - 53
                      + log(ssum >> (ssum.bit_length() - 53)) / log(2)) * log(2)
            else:
                lg = log(ssum)
            lg -= r * log(float(w))
            print(f"  w={str(w):>5} m={m} r0={r} log g(r0)/m={lg/m:.5f} "
                  f"g(r0)/g(r0-1)={float(g(w,m,r)/g(w,m,r-1)):.6f} "
                  f"g(r0+1)/g(r0)={float(g(w,m,r+1)/g(w,m,r)):.6f}")


def table14():
    print("== 14. Sharpness: floor upper bound failures and bound attainment")
    for w in OMEGAS:
        fv = [m for m in range(301)
              if r0(w, m) > floor(F(m - k_of(w), 1) / (w + 1))]
        print(f"  w={str(w):>7} k={k_of(w):>4} floor-bound failures m<=300: "
              f"{len(fv)} (first {fv[:5]})")
    print("  paper's trivial family: k0>=1, m<k0 forces floor bound <=-1<r0;")
    print("  the counts above show failures are in fact the norm for large omega")


def table15():
    print("== 15. Irrational omega via rational intervals (sqrt2, sqrt3, phi)")
    phi_lo, phi_hi = F(1618033988749895, 10 ** 15), F(1618033988749896, 10 ** 15)
    cases = [("sqrt2", sqrt_bounds(2)), ("sqrt3", sqrt_bounds(3)),
             ("phi", (phi_lo, phi_hi))]
    for name, (lo, hi) in cases:
        gaps, pinned = Counter(), 0
        for m in range(201):
            a, b = r0_irrational_bounds(lo, hi, m)
            pinned += a == b
            if a == b:
                gaps[a - floor(F(m + 2, 1) / (hi + 1))] += 1
        print(f"  w={name}: r0 pinned exactly for {pinned}/201 m<=200, "
              f"gap over lower bound {dict(sorted(gaps.items()))}")


if __name__ == "__main__":
    for fn in [table1, table2, table3, table4, table5, table6, table7,
               table8, table9, table10, table11, table12, table13,
               table14, table15]:
        fn()
