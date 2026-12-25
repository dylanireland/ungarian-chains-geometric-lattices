#!/usr/bin/env python3
"""Second check of the paper

    Ungarian Markov chains on primitive geometric lattices

It shares no code with verify.py and uses other matroids and other methods. Python 3, no other packages, exact numbers in
every test. Run it with  python3 second_check.py . The last line is CONFIRMED, or the program stops with an error.
The numbers of statements and sections are those of the paper.

Here a matroid is a set S of vectors over the field with 2 or 3 elements, or the set of edges of a graph. A cut is the set of
all vectors in S on which some linear function is not 0, or the set of all edges between a set of vertices and the other
vertices. The cocircuits are the smallest nonempty cuts, and the hyperplanes are their complements. Two points are in the
same connected component exactly if some cocircuit contains both.

Part 1. Proposition 1.4 and the bounds of Remark 2.2, for all sets of vectors of length 4 over the field with 2 elements, all
sets of pairwise independent vectors of length 3 over the field with 3 elements, all graphs with 6 vertices, and for random
larger examples.
Part 2. Lemma 2.1: examples with exactly (N+1)/2 hyperplanes that avoid a point, up to 31 points.
Part 3. Theorem 1.2. The mean number of steps is the sum over all flats of the mean time that the chain spends there, computed from the
top to the bottom. The chances of a step come from inclusion and exclusion.
Part 4. The subspaces of a space over the field with 2 elements, by dimension only, up to 127 points.
Part 5. Section 4: the chain of a product against two independent chains that run at the same time.
"""
import itertools
import random
import time
from fractions import Fraction

P_VALUES = (Fraction(1, 6), Fraction(1, 2), Fraction(3, 4))


# ------------------------------------------------------------------ matroids from vectors and graphs

def vectors(q, d):
    """One vector from each line through 0: the first entry that is not 0 is 1."""
    return [v for v in itertools.product(range(q), repeat=d) if next((c for c in v if c), 0) == 1]


def linear_cuts(points, q):
    d = len(points[0])
    out = set()
    for f in vectors(q, d):
        out.add(sum(1 << i for i, v in enumerate(points) if sum(a * b for a, b in zip(f, v)) % q))
    return out - {0}


def graph_cuts(vertices, edges):
    out = set()
    for side in range(1, 1 << (vertices - 1)):
        out.add(sum(1 << i for i, (u, v) in enumerate(edges) if (side >> u ^ side >> v) & 1))
    return out - {0}


def cocircuits(S, cuts):
    small = []
    for c in sorted({S & c for c in cuts} - {0}, key=lambda c: bin(c).count('1')):
        if all(c & d != d for d in small):
            small.append(c)
    return small


def bits(S):
    return [i for i in range(S.bit_length()) if S >> i & 1]


# ------------------------------------------------------------------ part 1

def test_set(S, cuts, count):
    """Proposition 1.4 and Remark 2.2 for the matroid on S. Returns nothing if S is not connected."""
    N = bin(S).count('1')
    if N < 3:
        return
    C = cocircuits(S, cuts)
    first, joined = S & -S, 0
    for c in C:
        if c & first:
            joined |= c
    if joined != S:
        return
    count[0] += 1
    for e in bits(S):
        h = sum(c >> e & 1 for c in C)
        assert 2 * h >= N + 1, 'Proposition 1.4'
        assert N <= len(C) <= h * (h + 1) // 2, 'Remark 2.2'
        if 2 * h == N + 1:
            assert known_form(S, cuts, e), 'an example of equality that is not in Section 2.3'
            count[1] += 1
        count[2] += 1


def known_form(S, cuts, e):
    """Is the pair (S, e) obtained from binary projective geometries by the construction of Lemma 2.1?"""
    N, C = bin(S).count('1'), cocircuits(S, cuts)
    if len(C) == N and all(2 * bin(c).count('1') == N + 1 for c in C):
        return True                  # N hyperplanes with (N-1)/2 points each, which happens only for these geometries
    rest = S & ~(1 << e)
    D = cocircuits(rest, cuts)
    for x in bits(rest):
        X = 1 << x
        for c in D:
            if c >> x & 1:
                X |= c
        for z in bits(rest & ~X):
            three = 1 << e | 1 << x | 1 << z
            if all(bin(c & three).count('1') != 1 for c in C):             # e, x, z are on a line
                return known_form(X, cuts, x) and known_form(rest & ~X, cuts, z)
    return False


def part_1():
    rng = random.Random(9)
    binary, ternary = vectors(2, 4), vectors(3, 3)
    k6 = list(itertools.combinations(range(6), 2))
    for name, size, cuts in (('sets of vectors of length 4 over GF(2)', len(binary), linear_cuts(binary, 2)),
                             ('sets of vectors of length 3 over GF(3)', len(ternary), linear_cuts(ternary, 3)),
                             ('graphs with 6 vertices', len(k6), graph_cuts(6, k6))):
        count = [0, 0, 0]
        for S in range(1, 1 << size):
            test_set(S, cuts, count)
        print('Part 1: all %d %s, %d connected with at least 3 points, equality for %d of %d points'
              % ((1 << size) - 1, name, *count), flush=True)
    k9 = list(itertools.combinations(range(9), 2))
    for name, size, cuts, number in (('sets of vectors of length 5 over GF(2)', 31, linear_cuts(vectors(2, 5), 2), 1500),
                                     ('sets of vectors of length 4 over GF(3)', 40, linear_cuts(vectors(3, 4), 3), 700),
                                     ('graphs with 9 vertices', len(k9), graph_cuts(9, k9), 150)):
        count = [0, 0, 0]
        for _ in range(number):
            S = sum(1 << i for i in rng.sample(range(size), rng.randint(6, size)))
            test_set(S, cuts, count)
        print('Part 1: %d random %s, %d connected, equality for %d of %d points' % (number, name, *count), flush=True)


# ------------------------------------------------------------------ part 2

def example(points, x, other, z):
    """The two sets of vectors over GF(2) side by side, and the new vector x + z. Returns the points with the new one first."""
    a, b = len(points[0]), len(other[0])
    left = [v + (0,) * b for v in points]
    right = [(0,) * a + w for w in other]
    return [points[x] + other[z]] + left + right


def part_2():
    rng = random.Random(23)
    blocks = [vectors(2, k) for k in (1, 2, 3, 4)]
    made, sizes = 0, set()
    pool = [(b, i) for b in blocks for i in range(len(b))]
    for points, e in pool:
        made += test_equality(points, e)
    while made < 400:
        (p1, x), (p2, z) = rng.choice(pool), rng.choice(pool)
        if len(p1[0]) + len(p2[0]) > 8 or len(p1) + len(p2) > 62:
            continue
        new = example(p1, x, p2, z)
        made += test_equality(new, 0)
        sizes.add(len(new))
        pool.append((new, 0))
    print('Part 2: exactly (N+1)/2 hyperplanes avoid the point in %d examples, N up to %d' % (made, max(sizes)), flush=True)


def test_equality(points, e):
    S = (1 << len(points)) - 1
    C = cocircuits(S, linear_cuts(points, 2))
    assert 2 * sum(c >> e & 1 for c in C) == len(points) + 1, 'Section 2.3'
    return 1


# ------------------------------------------------------------------ part 3

def step_chances(S, cuts, p):
    """All flats, largest first, and for every flat F the chances of the next state."""
    flats, new = {S}, [S]
    hyper = [S & ~c for c in cocircuits(S, cuts)]
    while new:
        new = [X for X in {F & H for F in new for H in hyper} if X not in flats]
        flats.update(new)
    order = sorted(flats, key=lambda F: -bin(F).count('1'))
    law = {}
    for F in order:
        under = [F & ~c for c in cocircuits(F, cuts)]
        chance = {}
        for G in order:
            if G & ~F == 0:
                # all chosen hyperplanes of F contain G, minus the cases in which something larger is left
                value = (1 - p) ** sum(1 for H in under if G & ~H)
                chance[G] = value - sum(c for K, c in chance.items() if G & ~K == 0)
        assert sum(chance.values()) == 1
        law[F] = {G: c for G, c in chance.items() if c}
    return order, law


def mean_time(order, law):
    """Adds up the mean time in each flat: the chance to come there, divided by the chance to leave in one step."""
    visit = {F: Fraction(0) for F in order}
    visit[order[0]] = Fraction(1)
    total = Fraction(0)
    for F in order[:-1]:
        leave = 1 - law[F].get(F, 0)
        total += visit[F] / leave
        for G, c in law[F].items():
            if G != F:
                visit[G] += visit[F] * c / leave
    assert visit[order[-1]] == 1
    return total


def part_3():
    rng = random.Random(8206)
    binary, ternary = vectors(2, 4), vectors(3, 3)
    k5 = list(itertools.combinations(range(5), 2))
    jobs = [((1 << 15) - 1, linear_cuts(binary, 2)), ((1 << 13) - 1, linear_cuts(ternary, 3)), ((1 << 10) - 1, graph_cuts(5, k5))]
    for size, cuts, number in ((15, jobs[0][1], 60), (13, jobs[1][1], 60), (10, jobs[2][1], 40)):
        jobs += [(sum(1 << i for i in rng.sample(range(size), rng.randint(3, size))), cuts) for _ in range(number)]
    done = 0
    for S, cuts in jobs:
        count = [0, 0, 0]
        test_set(S, cuts, count)
        if not count[0]:
            continue
        N = bin(S).count('1')
        least = min(sum(c >> e & 1 for c in cocircuits(S, cuts)) for e in bits(S))
        for p in P_VALUES:
            mean = mean_time(*step_chances(S, cuts, p))
            assert mean >= 1 + (1 - p) ** least
            assert (mean - 1) ** 2 <= (N / p) ** 2 * (1 - p) ** (N + 1), 'Theorem 1.2'
            done += 1
    print('Part 3: Theorem 1.2 for %d cases (matroid and p)' % done, flush=True)


# ------------------------------------------------------------------ part 4

def subspaces(n, k):
    """The number of k-dimensional subspaces of an n-dimensional space over the field with 2 elements."""
    top = bottom = 1
    for i in range(k):
        top *= 2 ** (n - i) - 1
        bottom *= 2 ** (i + 1) - 1
    return top // bottom


def part_4():
    print('Part 4: E for the subspaces of a space of dimension r over GF(2), N = 2^r - 1 (rounded, only to look at)')
    for p in (Fraction(1, 5), Fraction(1, 2)):
        mean = [Fraction(0)]
        for r in range(1, 8):
            # 2^r - 2^(r-j) hyperplanes do not contain a given subspace of dimension j
            contains = [(1 - p) ** (2 ** r - 2 ** (r - j)) for j in range(r + 1)]
            equal = [sum((-1) ** (i - j) * 2 ** ((i - j) * (i - j - 1) // 2) * subspaces(r - j, i - j) * contains[i]
                         for i in range(j, r + 1)) for j in range(r + 1)]
            assert sum(subspaces(r, j) * c for j, c in enumerate(equal)) == 1
            mean.append((1 + sum(subspaces(r, j) * equal[j] * mean[j] for j in range(r))) / (1 - equal[r]))
            N = 2 ** r - 1
            main_term = N / p * (1 - p) ** ((N + 1) // 2)
            assert mean[r] - 1 <= main_term, 'Theorem 1.2'
            if r > 1:
                assert mean[r] - 1 >= main_term * (1 - (N - 1) * (1 - p) ** ((N + 1) // 4)), 'Theorem 1.2, second part'
            if r == 4:
                points = vectors(2, 4)
                assert mean[r] == mean_time(*step_chances(2 ** 15 - 1, linear_cuts(points, 2), p)), 'two ways to compute E'
            if r > 1:
                print('  p = %s  r = %d  N = %3d  E = %.7f  E - 1 = %.4e  bound for E - 1: %.4e  quotient %.5f'
                      % (p, r, N, mean[r], mean[r] - 1, main_term, (mean[r] - 1) / main_term), flush=True)


# ------------------------------------------------------------------ part 5

def part_5():
    line, plane = vectors(2, 2), vectors(2, 3)
    point, four = vectors(2, 1), [(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 1)]
    done = 0
    for one, two in ((line, point), (four, point), (plane, point), (line, line), (line, four), (plane, line)):
        both = [v + (0,) * len(two[0]) for v in one] + [(0,) * len(one[0]) + w for w in two]
        for p in P_VALUES:
            whole = mean_time(*step_chances((1 << len(both)) - 1, linear_cuts(both, 2), p))
            parts = [step_chances((1 << len(m)) - 1, linear_cuts(m, 2), p) for m in (one, two)]
            (o1, l1), (o2, l2) = parts
            order = [(F, G) for F in o1 for G in o2]
            law = {(F, G): {(X, Y): a * b for X, a in l1[F].items() for Y, b in l2[G].items()} for F, G in order}
            e1, e2 = mean_time(o1, l1), mean_time(o2, l2)
            assert whole == mean_time(order, law) and max(e1, e2) <= whole <= e1 + e2 - 1, 'Section 4'
            done += 1
    print('Part 5: the chain of a product is a pair of independent chains, %d cases' % done, flush=True)


if __name__ == '__main__':
    start = time.time()
    part_1()
    part_2()
    part_3()
    part_4()
    part_5()
    print('%.0f seconds' % (time.time() - start))
    print('CONFIRMED')
