#!/usr/bin/env python3
"""Exact numerical certificate for An explicit improvement of the BFT bound."""

from collections import Counter
from fractions import Fraction as F
from functools import cache


P = F("0.276924")
GAP = (5 - 11 * P) / 2
ETA = F(530, 10**6)
ALPHA = F(127, 10) * ETA
M0 = F("0.318")
V0 = F("3.525")
C = F("0.069")
K = F("0.04047")
L = F("0.33")
Z = F("3.11")
H_STAR = F("2.0182")
THETA = F("0.0497")


@cache
def exp_bounds(x):
    """Degree-24 exponential bounds, rounded outwards."""
    assert 0 <= x < 26
    partial = term = F(1)
    for degree in range(1, 25):
        term *= x / degree
        partial += term
    upper = partial + term * x / 25 / (1 - x / 26)
    scale = 10**12
    return F((partial * scale) // 1, scale), F(-((-upper * scale) // 1), scale)


def packed_line(p, t, k, case):
    if case == 1:
        return k + 1 - p * (1 + t)**(k + 1) / t
    return k + F(3, 2) - p * (1 + t)**(k - 1) * (4*t*t + 5*t + 2) / (2*t)


def packed_height(p, t):
    """Evaluate the exact affine piece, choosing either at a common endpoint."""
    assert 0 < p <= F(7, 25) and 0 < t <= 1
    k = 1
    factor = p
    while True:
        if k >= 2 and factor * (1 + 2*t) >= 1:
            return packed_line(p, t, k, 1)
        if factor * (1 + 2*t + 2*t*t) >= 1:
            return packed_line(p, t, k, 2)
        factor *= 1 + t
        k += 1


def first_mass(lam, mean, p, reverse_mean, adjacent):
    q = 1 - p
    w = q - adjacent
    excess = mean + p*reverse_mean - q
    assert 0 <= adjacent <= q and excess >= 0 and lam*reverse_mean < 1
    positive = adjacent + (w*w / (w + lam*excess) if w else 0)
    return positive / (1 + lam) + p / (1 - lam*reverse_mean)


def check_constants():
    # Sections 2 and 3. Enclose beta and verify the packed-height slopes.
    sqrt5_lo, sqrt5_hi = F("2.23606797749"), F("2.23606797750")
    assert sqrt5_lo**2 < 5 < sqrt5_hi**2
    assert F("0.2769232") < (5-sqrt5_hi)/10 + ETA
    assert (5-sqrt5_lo)/10 + ETA < P < F(1, 3)
    assert P < F(7, 25) and (1-F(7, 25))**2 > F(1, 2)
    assert 0 < GAP < 1
    assert 2*GAP < H_STAR
    assert V0*(GAP-F(1, 2)) > F(3, 2)

    upper_small = F("1.17")
    p_min = (5-2*upper_small)/11
    t_min = F(11, 20)
    v_min = F(8, 13)
    assert p_min > F(1, 5) and 5*p_min > 1
    assert P*(1+v_min)*(1+2*v_min) < 1
    assert 1/p_min < (1+t_min)*(1+2*t_min+2*t_min*t_min)
    assert packed_line(P, t_min, 2, 2) > upper_small
    assert F("1.06") < GAP + F(1, 12)
    assert packed_height(P, F(20, 23)) > F("1.001")
    assert F(13, 20)*P*(1-t_min) < F(1, 12)

    for t in (v_min, F(1)):
        assert -4*t**3 - 42*t**2 + 70*t - 24 >= 0

    def threshold(t):
        return 1 + 2*t + 2*t*t

    def first_slope(t):
        return 2/t - F(37, 10) + F(47, 10)*t + 2*t*t

    t_high = F(20, 27)
    assert P*threshold(t_high) < 1 and 2-1/t_high == F(13, 20)
    assert P*max(first_slope(v_min), first_slope(t_high)) < 1

    a = F(12, 25)

    def second_slope(t):
        return 2*(1+a)/t - (5+2*a) + 6*t + 2*t*t

    def last_slope(t):
        return 2*t*t + F(9, 2)*t - 2-a + (1+a)/t

    t_high, t_middle = F(37, 50), F(9, 16)
    assert 2*t_high-1 == a and P*threshold(t_high) < 1
    assert P*max(second_slope(t_min), second_slope(t_high)) < 1
    assert P*max(last_slope(t_min), last_slope(t_middle)) < 1
    assert all((1+t)*(1+2*t) >= last_slope(t) for t in (t_middle, F(1)))

    x = 1 + 1/V0
    assert exp_bounds(x)[1] < 1/P
    assert exp_bounds(F(23, 45))[0] > F(5, 3)
    assert F(23, 45) < F(200, 391) and F(5, 3) < F(13, 10)**2
    assert F(91, 200)*x - F(23, 45)*F(13, 80) > F(1, 2)
    assert P*F(5, 3) < 1

    # Section 4. Comparable triples and the lower bound on displacement.
    assert min(3-3*P, F(7, 2)-F(19, 4)*P) > F("2.169")
    assert F("2.169")-1 < upper_small and 5*t_min-2 == F(3, 4)

    def variance(mean, t):
        return 2*((mean+P/t)**2/(1-P) + P/t**2) - mean**2

    def prefix_gap(r):
        return 1 + (r-1)*(M0-r/(2*(2*r+2*M0-1))) - F(".169")

    t = F(".42")
    assert packed_line(P, t, 3, 1) > 1+M0
    assert 3*variance(1+M0, t) < (7-M0)**2
    assert 4-6*P > 2+M0 and (1+2/P)/2 > 3+M0 and 1/(2*P) > 1
    assert max(prefix_gap(r) for r in (3, 4)) < 1
    for r, t in ((5, F(".6")), (6, F(".55"))):
        mean = prefix_gap(r)
        assert packed_line(P, t, 2, 2) > mean
        assert 3*variance(mean, t) < (r-M0)**2

    # Section 5. The run corollary and the analytic ternary ranges.
    counts = [1, 1]
    for _ in range(2, 6):
        counts.append(counts[-1]+counts[-2])
    assert [F(counts[s-2], counts[s]) for s in (2, 4, 5)] == [F(1, 2), F(2, 5), F(3, 8)]
    assert F(3, 8)*(1-F(1, 9)) == F(1, 3)
    assert 2 < H_STAR < F("2.06") < F("2.146")
    assert F("2.146")-GAP < upper_small
    assert P*V0/2 < Z and F(25, 24) < Z
    assert P*(V0*(F("2.146")-1)-2)/2 + P*P < Z*(F("2.146")-2+ALPHA)
    assert F(25, 24)*(F("2.06")-2*GAP) + P*P < Z*(F("2.06")-2+ALPHA)
    assert V0*(1-F(1, 2)) > 1
    assert F(50, 33) < Z
    lower, upper = F("3.65"), F("3.675")
    assert (4*lower+1)**2 < 49*5 < (4*upper+1)**2
    assert 9+upper < F(127, 10)
    assert lower-F(3, 2) > F(21, 10)
    return lower, upper


def check_one_step():
    assert 9*C/(2*M0) < 1
    assert packed_height(P, F(1)) == GAP
    for i in range(1000, 4500):
        t = F(1000, i)
        mean = packed_height(P, t)
        m = max(M0, (mean-1)/2)
        b = F(i+1, 1000)
        value = first_mass(C/m, mean, P, b, P*t)
        assert m*(value-1) < -K + L*(mean-GAP), i

    assert -C/(1+C/M0) < -K + L*(1-GAP)
    assert packed_height(P, F(2, 9)) > F("1.9")
    for u in (F(0), F(10, 9)):
        negative = 2*C*V0*(1+u/2)
        positive = 2*C*(1+u)+P*negative
        assert negative < 1
        value = (1-P)**2/(1-P+positive) + P/(1-negative)
        assert value-1 < 2*u*(-K+L*(1-GAP))+2*L
    print("One-step estimate: 3500 intervals and both residual endpoints.")


def check_triple_cells():
    step = F(1, 5000)
    assert 2*GAP+530*step < F("2.06") < 2*GAP+531*step
    thresholds = []
    numerator = 10000
    for j in range(532):
        while packed_height(P, F(numerator, 10000)) <= GAP+j*step:
            numerator -= 1
            assert numerator > 0
        # The previous threshold is an upper bound by monotonicity.
        thresholds.append(F(numerator, 10000))

    retained = excluded = outer_checks = 0
    for r in range(531):
        lower = 2*GAP+r*step
        upper = lower+step
        for j in range((r+1)//2+1):
            t1, t2 = thresholds[j+1], thresholds[r+1-j]
            emax = P*(2-t1-t2)
            smax = min(P, F(3, 2)*emax)
            if F(7, 2)-11*smax > upper:
                excluded += 1
                continue
            assert lower >= H_STAR
            room = Z*(lower-2+ALPHA)-P*(1/t1+1/t2-2)/2
            assert room >= 0
            retained += 1
            if room < min(P*P, smax, emax/2):
                t = max(F(1, 4), 1-room/smax)
                assert packed_height(smax, t) > upper, (r, j)
                outer_checks += 1
    assert (excluded, retained, outer_checks) == (34532, 36489, 3356)
    print("Antichain grid: 71021 cells, 34532 excluded, 36489 retained, 3356 outer checks.")


def check_mixed_and_final(case_d_lower, case_d_upper):
    for low, high, a1_cap, mass in (
        (2-ALPHA, F("2.009"), F(".181"), F(".385")),
        (F("2.009"), F("2.02"), F(".2"), F(".448")),
    ):
        total = 2*P
        objective = max(4*t+3*total**2/(4*t) for t in (a1_cap, P))
        assert 9*total+objective < 7+2*(2-high)
        r_bound = (2*(9+case_d_upper)*ETA+F(7, 2)*(high-2))/(case_d_lower-F(3, 2))
        assert 2*a1_cap+r_bound < mass
        saving = (2*K+THETA-L*(low-2*GAP))/M0
        assert first_mass(C/M0, low, F(0), F(0), mass)*exp_bounds(saving)[1] < 1
    high = F("2.02")
    saving = (2*K+THETA-L*(high-2*GAP))/M0
    assert exp_bounds(saving)[1] < 1+C*high/M0

    epsilon, gamma = 1-GAP, ALPHA/2
    kappa = K-L*epsilon
    assert epsilon >= 4*gamma > 0 and kappa > 0
    d_star = H_STAR-2+ALPHA
    slope = L+THETA/d_star
    saving = THETA*(1-ALPHA/d_star)
    rate = kappa+saving/2
    parity = saving/2+(slope-L)*epsilon
    assert slope > 0 and saving > 0 and parity > 0

    assert packed_height(P, F(9, 10)) > 1
    a0 = 1-epsilon/(2*M0)
    assert a0 > 0 and a0*a0/ALPHA > 137
    q, b = Z*ALPHA, Z*epsilon+P/18
    s = (3*epsilon/2-gamma)/M0
    assert s > 0
    low, high = 85-1/(2*M0), 85+1/(2*M0)
    assert 85*M0 > 2
    assert exp_bounds(F("3.35"))[0] > high*M0 > 1
    assert q*high > a0 and P > F(21, 8)*q

    c0 = (1+exp_bounds(parity/M0)[1])/2
    c1 = c0-1
    e_lower, e_upper = exp_bounds(slope*s)
    terms = ((rate-slope*gamma, e_upper), (rate+slope*gamma, 1/e_lower))
    assert all(k*low > 2 for k, _ in terms)

    def tail_at(u):
        return c0/2*sum(a*(u/k+1/k**2)/exp_bounds(k*u)[0] for k, a in terms)

    alternating = c1/(2*M0)*sum(
        a*(low+1/(2*M0))/exp_bounds(k*low)[0] for k, a in terms
    )
    endpoints = max(q*u*u/2+tail_at(u) for u in (low, high))
    short = (q*high-a0)/M0+(P-F(21, 8)*q+F("4.35")*(q+b))/M0**2
    upper = endpoints+short+alternating
    assert upper < 137
    print("Mixed gaps and maximum cut: strict lower and upper comparisons with 137 verified.")


def check_cut_figure():
    # Indices are offsets from the maximum cut m.
    span = 3
    arrows = [(-2, 1), (-1, 2), (0, 3)]
    assert arrows == [(left, left+span) for left in range(1-span, 1)]
    for endpoints, expected in (
        ([left for left, _ in arrows], {-3: -1, 0: 1}),
        ([right for _, right in arrows], {0: -1, 3: 1}),
    ):
        flow = Counter()
        for endpoint in endpoints:
            flow[endpoint] += 1
            flow[endpoint-1] -= 1
        assert {index: value for index, value in flow.items() if value} == expected


def main():
    if not __debug__:
        raise SystemExit("Run Python without -O so that the certificate checks are enabled.")
    c_lower, c_upper = check_constants()
    check_one_step()
    check_triple_cells()
    check_cut_figure()
    check_mixed_and_final(c_lower, c_upper)
    print("Verified: delta(P) > (5-sqrt(5))/10 + 530/10^6 > 0.2769232.")


if __name__ == "__main__":
    main()
