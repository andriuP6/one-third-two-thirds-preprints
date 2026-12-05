#!/usr/bin/env python3
"""Exact finite checks for Balanced pairs in diamond-free incomparability graphs."""

from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import combinations, product
from math import comb

THIRD = F(1, 3)


def order(labels, relations):
    """Transitive successor sets of a poset given by strict relations."""
    successors = {u: set() for u in labels}
    for u, v in relations:
        successors[u].add(v)
    for intermediate in labels:
        for u in labels:
            if intermediate in successors[u]:
                successors[u].update(successors[intermediate])
    assert all(u not in successors[u] for u in labels)
    return successors


def incomparable(poset, a, b):
    return a != b and a not in poset[b] and b not in poset[a]


def central_edges(poset):
    edges = set()
    for a, b in combinations(poset, 2):
        if not incomparable(poset, a, b):
            continue
        common = [u for u in poset if incomparable(poset, a, u) and incomparable(poset, b, u)]
        if any(not incomparable(poset, u, v) for u, v in combinations(common, 2)):
            edges.add(frozenset((a, b)))
    return edges


def extensions(poset):
    labels = tuple(poset)
    predecessors = tuple(
        sum(1 << i for i, u in enumerate(labels) if v in poset[u])
        for v in labels
    )

    @cache
    def words(remaining):
        if not remaining:
            return ((),)
        return tuple(
            (u,) + tail
            for i, u in enumerate(labels)
            if remaining >> i & 1 and not predecessors[i] & remaining
            for tail in words(remaining ^ (1 << i))
        )

    return words((1 << len(labels))-1)


def chance(words, a, b):
    return F(sum(word.index(a) < word.index(b) for word in words), len(words))


def check_figure():
    poset = order("abcd", (("c", "d"),))
    graph = {"".join((a, b)) for a, b in combinations(poset, 2) if incomparable(poset, a, b)}
    assert graph == {"ab", "ac", "ad", "bc", "bd"}
    assert central_edges(poset) == {frozenset("ab")}


def check_antichain_signs():
    examined = 0
    for signs in product((-1, 0, 1), repeat=5):
        if signs.count(-1) > 1 or signs.count(1) > 1:
            continue
        differences = [a-b for a, b in zip(signs, signs[1:])]
        bias = [(difference > 0) - (difference < 0) for difference in differences]
        assert sum(w*b for w, b in zip((1, 2, 2, 1), bias)) <= 2
        examined += 1
    assert examined == 31
    assert (4-2)*(4-1)-6 == 0
    assert 20-8*(F(3, 2)+F(3, 4))-2*F(3, 2)*F(3, 4)+(4-3)*F(4, 3) == F(13, 12)
    assert 20-8*(F(2, 3)+F(2, 3))-2*F(2, 3)**2 == F(76, 9)
    r = F(2, 5)
    # The number of pairs of positive integers with maximum j is 2j-1.
    assert 2*r/(1-r)**2-r/(1-r)+r/(1-r) == F(20, 9)
    assert -F(4, 9)+F(32, 27)*3 > 0
    assert F(2, 4)+F(2, 3*4*3) < 1
    assert F(4, 6)+F(10, 3*6*5) < 1


def check_antichain_witness():
    k = tuple("abxcd")
    lower = tuple(f"l{i}" for i in range(5))
    upper = tuple(f"u{i}" for i in range(5))
    relations = list(zip(lower, lower[1:])) + list(zip(upper, upper[1:]))
    relations += [(u, v) for u in lower for v in upper]
    relations += [(u, v) for i, u in enumerate(lower) for v in k
                  if v != "a" and (v != "b" or i < 3)]
    relations += [(u, v) for j, v in enumerate(upper) for u in k
                  if u != "d" and (u != "c" or j >= 2)]
    poset = order(lower+k+upper, relations)
    assert central_edges(poset) == {frozenset("ab"), frozenset("cd")}
    words = extensions(poset)
    assert len(words) == 1374
    expected = (918, 1104, 1200, 1254, 969, 1119, 1200, 969, 1104, 918)
    assert all(value > 2*1374//3 for value in expected)
    assert tuple(chance(words, a, b) for a, b in combinations(k, 2)) == tuple(
        F(value, len(words)) for value in expected
    )
    assert chance(words, "a", lower[2]) == F(77, 229)
    # Count lower placements without the central or upper words.
    slots = {"a": range(5), "b": range(3, 5)}
    counts = Counter({"": 1})
    for a_slot in slots["a"]:
        counts["a"] += 1
        for b_slot in slots["b"]:
            counts["ab"] += a_slot <= b_slot
            counts["ba"] += b_slot <= a_slot
    counts["b"] = len(slots["b"])
    assert counts == {"": 1, "a": 5, "b": 2, "ab": 9, "ba": 3}


def check_diagonal_numbers():
    bound = (1-(2*F(1, 9))/(1+F(1, 81)))/2
    assert bound == F(16, 41)
    n = 3
    h = comb(n+1, 2)
    assert (h+2*n+1, h) == (13, 6)
    assert (h+n, h) == (9, 6) and (h+n, h+n) == (9, 9)
    assert F(13+9, 6+6) < 2 and F(13+9, 6+9) < 2
    assert comb(5, 2) > 2*4+1


def placement(n, i):
    weight = n*(n+1+i)
    return F(n+i, weight), F(n, weight), F(n*i, weight)


def check_two_pair_bounds():
    def first_case(n, i, m, j):
        u, _, s = placement(n, i)
        v, _, t = placement(m, j)
        return u+v+3*(s+t+s*v+t*u)

    assert first_case(1, 0, 1, 0) == 1
    assert first_case(1, 0, 3, 1) == F(5, 3)
    assert first_case(3, 1, 4, 1) == F(11, 6)
    assert first_case(3, 1, 3, 1) == F(154, 75)
    u, a, _ = placement(3, 1)
    assert 2*u*a == F(8, 75)
    assert F(154, 75) < 2+2*u*a

    def surplus(n, i, m, j, g, alpha, gamma):
        u, _, s = placement(n, i)
        v, _, t = placement(m, j)
        return g*(3*(s+t)-2)+alpha*u*(1+3*t)+gamma*v*(1+3*s)

    assert surplus(1, 1, 1, 1, 1, 0, 0) == 0
    assert 2*(3*(F(1, 5)+F(1, 5))-2)+2*F(1, 2)*(1+3*F(1, 5)) == 0
    assert surplus(1, 0, 1, 1, 1, 1, 0) == 0
    assert surplus(4, 1, 1, 1, 1, 1, 0) < 0
    assert surplus(3, 1, 1, 1, 2, 1, 0) < 0
    assert surplus(3, 1, 2, 1, 1, 1, 0) < 0

    def count_surplus(g, m, gamma):
        return m*((3-21*m)*g+4*m+20)+24*gamma*(m+1)

    for g, m, gamma in product(range(1, 5), range(1, 5), range(2)):
        if gamma and (g < 2 or m < 3):
            continue
        recovered = 15*m*(m+2)*surplus(3, 1, m, 1, g, 1, gamma)
        assert count_surplus(g, m, gamma) == recovered
    assert count_surplus(1, 1, 0) == 6
    assert max(count_surplus(1, 2, 0), count_surplus(2, 1, 0)) == -12
    assert count_surplus(2, 3, 1) == -168


def check_frontier_witness():
    labels = ("p", "a", "b", "c", "z", "d", "q", "h0", "h1", "t0", "t1")
    relations = [
        ("p", "b"), ("p", "h0"), ("h0", "h1"), ("h1", "c"),
        ("a", "c"), ("a", "z"), ("b", "z"), ("h1", "z"),
        ("b", "d"), ("c", "d"), ("b", "t0"), ("c", "t0"),
        ("t0", "t1"), ("t1", "q"), ("z", "q"),
    ]
    poset = order(labels, relations)
    assert central_edges(poset) == {frozenset("ab"), frozenset("zd")}
    assert all(v in poset[u] for u in "ab" for v in "zd")
    singles = {u for u in labels if u not in "abzd"}
    asymmetric = {
        x for x in singles for a, b in (("a", "b"), ("z", "d"))
        if incomparable(poset, a, x) != incomparable(poset, b, x)
    }
    assert asymmetric == {"p", "c", "q"} and "c" in poset["p"] and "q" in poset["c"]
    words = extensions(poset)
    assert len(words) == 345
    neighbors = list(zip(labels[:6], labels[1:7]))
    assert [pair for pair in combinations(labels[:7], 2) if incomparable(poset, *pair)] == neighbors
    expected = (F(91, 115), F(77, 115), F(19, 23), F(19, 23), F(77, 115), F(91, 115))
    assert tuple(chance(words, a, b) for a, b in neighbors) == expected
    assert all(p > 2*THIRD for p in expected)
    assert chance(words, "a", "h0") == F(163, 345)


def main():
    if not __debug__:
        raise SystemExit("Run Python without -O.")
    check_figure()
    check_antichain_signs()
    check_antichain_witness()
    check_diagonal_numbers()
    check_two_pair_bounds()
    check_frontier_witness()
    print("Verified the diamond figure, antichain and frontier witnesses (1374 and 345 extensions),")
    print("and the rational placement, compensation and two-pair bounds.")


if __name__ == "__main__":
    main()

