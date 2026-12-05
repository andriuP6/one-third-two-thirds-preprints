#!/usr/bin/env python3
"""Exact certificates for Insertion slots and couplings for linear extensions."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import combinations, permutations, product
from math import comb

THIRD = F(1, 3)


def extensions(pred, subset=None):
    """Enumerate words of an induced order, using transitive predecessor masks."""
    initial = (1 << len(pred)) - 1 if subset is None else subset

    @cache
    def from_remaining(remaining):
        if not remaining:
            return ((),)
        return tuple(
            (label,) + tail
            for label, down in enumerate(pred)
            if remaining >> label & 1 and not down & remaining
            for tail in from_remaining(remaining ^ (1 << label))
        )

    return from_remaining(initial)


def natural_orders(n):
    if n == 0:
        yield ()
        return
    for pred in natural_orders(n-1):
        for ideal in ideals(pred):
            yield pred + (ideal,)


def ideals(pred):
    for selection in range(1 << len(pred)):
        if all(not down & ~selection for u, down in enumerate(pred) if selection >> u & 1):
            yield selection


def balanced(numerator, denominator):
    return denominator <= 3*numerator <= 2*denominator


def precedes(word, a, b):
    return word.index(a) < word.index(b)


def mass(words, a, b):
    return F(sum(precedes(word, a, b) for word in words), len(words))


def oriented_pairs(words, labels):
    return {
        (a, b): p
        for a, b in combinations(labels, 2)
        if THIRD <= (p := mass(words, a, b)) <= 2*THIRD
    }


def projected(words, *removed):
    return Counter(tuple(u for u in word if u not in removed) for word in words)


def bounds_for_slots(pred, word, z):
    r = max((i for i, u in enumerate(word, 1) if pred[z] >> u & 1), default=0)
    s = min((i for i, u in enumerate(word, 1) if pred[u] >> z & 1), default=len(word)+1)
    return r, s


def common_end(a, b, targets, all_targets):
    if not targets:
        return set()
    left, right, previous = set(), set(), set()
    for u, v in zip(a, b):
        left.add(u)
        right.add(v)
        if left == right:
            reached = targets <= left if all_targets else bool(targets & left)
            if reached:
                return left - previous
            previous = left.copy()
    raise AssertionError("The full ideal must meet the condition.")


def segment_costs(pred, z, a, b):
    full = extensions(pred)
    reduced = projected(full, z)
    d = {u for u in range(len(pred)) if pred[z] >> u & 1}
    u = {v for v in range(len(pred)) if pred[v] >> z & 1}
    ends = {word: bounds_for_slots(pred, word, z) for word in reduced}
    inc = dec = 0
    pair = {a, b}
    for sigma, tau in combinations(reduced, 2):
        orient = int(precedes(sigma, a, b)) - int(precedes(tau, a, b))
        if orient == 0:
            continue
        r1, s1 = ends[sigma]
        r2, s2 = ends[tau]
        change = orient*((r2-r1)*(pair <= common_end(sigma, tau, d, True))
                         +(s1-s2)*(pair <= common_end(sigma, tau, u, False)))
        inc += max(0, change)
        dec += max(0, -change)
    denominator = len(full)*len(reduced)
    return F(inc, denominator), F(dec, denominator)


def check_comparison_examples():
    words = extensions((0, 0, 1, 3))
    assert mass(words, 2, 1) == F(1, 5)
    assert (0, 2, 1, 3) in words
    pred = (0, 0, 1, 3)
    interval = {0, 3}
    contracted = {v: {u for u in (1, 2) if pred[v] >> u & 1} for v in (1, 2)}
    contracted["m"] = {u for u in (1, 2) if any(pred[v] >> u & 1 for v in interval)}
    for v in (1, 2):
        if any(pred[v] >> u & 1 for u in interval):
            contracted[v].add("m")
    assert [w for w in permutations((1, "m", 2))
            if all(precedes(w, u, v) for v in w for u in contracted[v])] == [(1, "m", 2)]

    pred = (0, 0, 1, 5)
    words = extensions(pred)
    q = projected(words, 3)
    assert mass(q, 1, 2) == F(2, 3)
    assert segment_costs(pred, 3, 1, 2) == (F(0), F(1, 6))
    assert all(min(p-THIRD, 2*THIRD-p) < sum(segment_costs(pred, 3, *pair))
               for pair, p in oriented_pairs(q, range(3)).items())
    assert max(mass(words, 3, u) for u in range(3)) < THIRD

    for pred, z, first, pq, pp in (
        ((0, 0, 0, 3, 15), 3, 2, F(1, 3), F(1, 4)),
        ((0, 0, 1, 7), 2, 1, F(1, 2), F(1, 3)),
    ):
        words = extensions(pred)
        q = projected(words, z)
        assert F(sum(w[0] == first for w in q), len(q)) == pq
        assert F(sum(w[0] == first for w in words), len(words)) == pp
        assert pp/pq < F(len(pred)-1, len(pred))
    assert mass(extensions((0, 0, 0, 3, 15)), 3, 2) == F(1, 4)

    histogram = Counter(projected(extensions((0, 0, 1, 1, 3, 31)), 4).values())
    assert histogram == {1: 2, 2: 2, 3: 4}
    assert [sum(c*max(0, w-k) for w, c in histogram.items()) for k in range(4)] == [18, 10, 4, 0]
    assert histogram[2]**2 < histogram[1]*histogram[3]

    pred = (0, 0, 2, 6, 3, 19, 31)
    words = extensions(pred)
    q = projected(words, 4)
    assert [mass(words, *pair) for pair in ((2, 4), (3, 4))] == [F(17, 25), F(8, 25)]
    assert oriented_pairs(q, (0, 1, 2, 3, 5, 6)) == {(0, 2): F(8, 13), (3, 5): F(8, 13)}
    assert all(mass(words, *pair) == F(18, 25) for pair in ((0, 2), (3, 5)))
    assert oriented_pairs(words, range(7)) == {(0, 1): F(9, 25), (5, 6): F(16, 25)}

    pred = (0, 0, 2, 2, 2, 19, 51, 115, 243, 15)
    words = extensions(pred)
    q = projected(words, 9)
    assert len(words) == 438 and len(q) == 154
    assert [mass(order, 0, 4) for order in (q, words)] == [F(7, 11), F(139, 219)]
    assert F(7, 11) - F(139, 219) == F(4, 2409)
    assert all(pred[v] >> u & 1 for u, v in combinations(range(4, 9), 2))


def check_opposite_extremes():
    for pred, pair, expected, maximum_risk in (
        ((0, 0, 1, 1, 7), (1, 3), (6, 8, 8, 11), F(3, 11)),
        ((0, 0, 1, 5, 5, 15, 47), (1, 3), (11, 14, 14, 18), F(2, 9)),
    ):
        n = len(pred)
        x, z = 0, n-1
        p = extensions(pred)
        lower = tuple(word for word in p if word[0] == x)
        upper = tuple(word for word in p if word[-1] == z)
        q = tuple(word for word in lower if word[-1] == z)
        assert tuple(map(len, (q, lower, upper, p))) == expected
        assert max(mass(p, u, x) for u in range(1, n)) == maximum_risk
        assert max(mass(p, z, u) for u in range(n-1)) == maximum_risk
        assert pred[2] & 1 and pred[z] >> 2 & 1
        if n == 5:
            assert [mass(order, *pair) for order in (q, lower, upper, p)] == [
                F(1, 2), F(5, 8), F(5, 8), F(8, 11)
            ]
            assert F(len(p)*len(q), len(lower)*len(upper)) == F(33, 32)
        else:
            assert oriented_pairs(q, range(1, z)) == {(1, 3): F(7, 11), (3, 4): F(7, 11)}
            assert all(mass(p, *pair) == F(13, 18) for pair in ((1, 3), (3, 4)))
            assert oriented_pairs(p, range(n)) == {(1, 2): F(4, 9), (4, 5): F(5, 9)}
            gamma = F(n*len(lower)*len(upper), (n-1)*len(p)*len(q))
            assert gamma == F(343, 297)
            for pair, expected_interval in (
                ((1, 2), (F(19, 54), F(14, 27))), ((4, 5), (F(13, 27), F(35, 54)))
            ):
                p_q, p_l, p_u = (mass(order, *pair) for order in (q, lower, upper))
                assert (1-gamma*(1-p_l)*(1-p_u)/(1-p_q), gamma*p_l*p_u/p_q) == expected_interval
    two_chains = extensions((0, 0, 1, 2))
    assert mass(two_chains, 1, 0) == mass(two_chains, 2, 3) == F(1, 2)


def beta_lower(m, k, c):
    return sum(
        F(m*comb(m-1, k-1)*(-1)**j*comb(m-k, j), (k+j)*(k+j+1))*c**(k+j+1)
        for j in range(m-k+1)
    )


def check_envelope():
    pred, z = (0, 0, 0, 1, 6, 11), 4
    words = extensions(pred)
    q = projected(words, z)
    labels = [u for u in range(6) if u != z]
    best = max(
        min(count, len(q)-count) for a, b in combinations(labels, 2)
        for count in (sum(precedes(w, a, b) for w in q),)
    )
    top = sorted(q.values(), reverse=True)[:len(q)-best]
    assert F(sum(top), len(words)) == F(24, 35)
    for (a, b), target, linear, envelope in (
        ((1, 2), F(19, 35), F(67, 175), F(229311, 546875)),
        ((2, 1), F(16, 35), F(58, 175), F(26622, 78125)),
    ):
        counts = Counter(w.index(b)-w.index(a) for w in q if precedes(w, a, b))
        adjacent = sum(w.index(b) == w.index(a)+1 for w in words)
        center = F(adjacent, 5*counts[1])
        assert sum(count*(6*center-k) for k, count in counts.items())/len(words) == linear
        assert F(6, len(words))*sum(
            count*beta_lower(5, k, center) for k, count in counts.items()
        ) == envelope
        assert mass(words, a, b) == target and target >= envelope > THIRD


def sweep(pred, word):
    word = list(word)
    chain = [word[0]]
    arrivals = {word[0]: tuple(word)}
    departures = {}
    for i in range(len(word)-1):
        active, right = word[i:i+2]
        if pred[right] >> active & 1:
            departures[active] = tuple(word)
            arrivals[right] = tuple(word)
            chain.append(right)
        else:
            word[i], word[i+1] = right, active
    departures[chain[-1]] = tuple(word)
    return chain, arrivals, departures


def check_promotion_and_cut():
    # Label a,b,z,c by 0,1,2,3 to preserve natural numbering.
    a, b, z, c = range(4)
    pred = (0, 0, 1, 5)
    word = (a, b, c)
    r, s = bounds_for_slots(pred, word, z)
    assert (r, s) == (1, 3)
    arrival, departure = word[:r]+(z,)+word[r:], word[:s-1]+(z,)+word[s-1:]
    chain, starts, ends = sweep(pred, arrival)
    assert chain == [a, z, c]
    assert starts[z] == arrival and ends[z] == departure
    visits = []
    for extension in extensions(pred):
        chain, starts, ends = sweep(pred, extension)
        if z in chain:
            reduced = tuple(label for label in starts[z] if label != z)
            assert reduced == tuple(label for label in ends[z] if label != z)
            visits.append(reduced)
    assert Counter(visits) == dict.fromkeys(extensions(pred, 11), 1)

    # u=0, chain successors=1,2,3, v=4.
    pred = (0, 1, 3, 7, 0)
    words = extensions(pred)
    assert mass(words, 4, 0) == F(1, 5)
    cover = tuple(w for w in words if w.index(1) == w.index(0)+1)
    deletion = tuple(w for w in words if w[0] == 4)
    assert tuple(map(len, (cover, deletion))) == (4, 1)
    assert (mass(cover, 4, 0), mass(deletion, 4, 0)) == (F(1, 4), F(1))
    assert F(sum(precedes(w, 4, 0) for w in cover+deletion), len(words)) == F(2, 5)


def check_minimal_small_orders():
    """All labelings are covered by natural orders and scans over marked labels."""
    counts = []
    for n in range(1, 7):
        total = 0
        for pred in natural_orders(n):
            total += 1
            if n < 3:
                continue
            full = extensions(pred)
            e = len(full)
            risks = Counter(pair for w in full for pair in combinations(w, 2))
            for z, down in enumerate(pred):
                if not down or not any(mask >> z & 1 for mask in pred):
                    continue
                q = projected(full, z)
                if n < 6:
                    hist = Counter(q.values())
                    assert all(hist[k]**2 >= hist[k-1]*hist[k+1] for k in hist)
                if all(not balanced(risks[z, u], e) for u in range(n) if u != z):
                    if n < 5:
                        p_head = Counter(w[0] for w in full)
                        q_head = Counter(w[0] for w in q)
                        assert all(p_head[u]*len(q)*n >= c*e*(n-1) for u, c in q_head.items())
                    pairs = [(a, b) for a, b in combinations(next(iter(q)), 2)
                             if balanced(sum(precedes(w, a, b) for w in q), len(q))]
                    assert not pairs or any(balanced(risks[a, b], e) for a, b in pairs)
            if n < 4:
                continue
            # A natural labeling can always put the marked extremes first and last.
            x, z = 0, n-1
            if any(3*risks[u, x] >= e for u in range(1, n)):
                continue
            if any(3*risks[z, u] >= e for u in range(n-1)):
                continue
            first = tuple(w for w in full if w[0] == x)
            last = tuple(w for w in full if w[-1] == z)
            core = tuple(w for w in first if w[-1] == z)
            baselines = oriented_pairs(core, range(1, z))
            assert not baselines or any(balanced(risks[a, b], e) for a, b in baselines)
            if n == 4:
                for a, b in baselines:
                    if THIRD <= mass(first, a, b) <= 2*THIRD and THIRD <= mass(last, a, b) <= 2*THIRD:
                        assert balanced(risks[a, b], e)
        counts.append(total)
    assert counts == [1, 2, 7, 40, 357, 4824]


def canonical_relations(pred):
    """Canonical relation within classes of equal in- and out-degree."""
    groups = defaultdict(list)
    for u, down in enumerate(pred):
        groups[bin(down).count("1"), sum(mask >> u & 1 for mask in pred)].append(u)
    records = []
    for partition in product(*(permutations(groups[key]) for key in sorted(groups))):
        order = tuple(u for group in partition for u in group)
        records.append(tuple(
            sum(1 << i for i, u in enumerate(order) if pred[v] >> u & 1)
            for v in order
        ))
    return min(records)


def check_chain_exterior_minimality():
    """All smaller predecessor ideals with a chain outside them."""
    representative_counts = []
    for d in range(1, 7):
        representatives = {}
        for pred in natural_orders(d):
            representatives.setdefault(canonical_relations(pred), pred)
        representative_counts.append(len(representatives))
        for pred in representatives.values():
            end = (1 << d)-1
            all_ideals = tuple(ideals(pred))
            smaller = {}
            for mask in all_ideals:
                below_other = 0
                for u, down in enumerate(pred):
                    if mask >> u & 1:
                        below_other |= down
                smaller[mask] = tuple(mask ^ (1 << u) for u in range(d)
                                      if (mask & ~below_other) >> u & 1)

            @cache
            def vector(profile):
                counts = [0]*(end+1)
                if not profile:
                    counts[0] = 1
                    for mask in all_ideals[1:]:
                        counts[mask] = sum(counts[rest] for rest in smaller[mask])
                else:
                    previous = vector(profile[:-1])
                    for mask in all_ideals:
                        if not profile[-1] & ~mask:
                            counts[mask] = previous[mask] + sum(counts[rest] for rest in smaller[mask])
                return counts

            @cache
            def lift_count(profile):
                return sum(vector(profile[:k])[end] for k in range(len(profile)+1))

            def profiles(prefix=()):
                if len(prefix) >= 2:
                    yield prefix
                if len(prefix) == 8-d:
                    return
                last = prefix[-1] if prefix else 0
                for ideal in all_ideals[:-1]:
                    if not last & ~ideal:
                        yield from profiles(prefix+(ideal,))

            for profile in profiles():
                e = vector(profile)[end]
                lifts = lift_count(profile)
                for j, ideal in enumerate(profile):
                    for x, down in enumerate(pred):
                        if ideal >> x & 1:
                            continue
                        marked = down | (1 << x)
                        forced = profile[:j] + tuple(mask | marked for mask in profile[j:])
                        assert e*lift_count(forced) >= vector(forced)[end]*lifts, (pred, profile, j, x)
    assert representative_counts == [1, 2, 5, 16, 63, 318]


def main():
    if not __debug__:
        raise SystemExit("Run Python without -O.")
    check_comparison_examples()
    check_opposite_extremes()
    check_envelope()
    check_promotion_and_cut()
    check_minimal_small_orders()
    check_chain_exterior_minimality()
    print("Verified the exact witnesses, rational envelope bounds, promotion figure,")
    print("and the minimality censuses through six labels and through nine for the chain exterior.")


if __name__ == "__main__":
    main()

