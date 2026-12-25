#!/usr/bin/env python3
"""Checks the statements of the paper

    Ungarian Markov chains on primitive geometric lattices

on small matroids. Python 3, no other packages, only whole numbers and fractions in every test. The numbers of
statements and sections are those of the paper.
Run it with  python3 verify.py . The last line is CONFIRMED, or the program stops with an error.

The objects. A simple matroid is a finite set of points in which some subsets, the hyperplanes, are marked, for example
the points of a figure in space and the planes through at least three of them that are not on a line. Here it is a pair
(n, hyper): the points are 0, 1, ..., n-1, and hyper lists the hyperplanes, each as a whole number whose binary digits
say which points it contains. The flats are the intersections of hyperplanes and the set of all points.

The chain. The state is a flat, at the start the set of all points. The hyperplanes of the current state F are the largest
proper subsets of F that are flats. In every step each of them is chosen with probability p, independently of the others,
and the next state consists of the points that lie in all chosen ones. E is the mean number of steps until no point is
left.

The claims, for a connected simple matroid with N points.
Proposition 1.4: every point lies outside at least (N+1)/2 hyperplanes.
Theorem 1.2: 1 <= E <= 1 + (N/p) (1-p)^((N+1)/2).
"""
import time
from fractions import Fraction
from math import comb

KNOWN_NUMBERS = {1: 1, 2: 1, 3: 2, 4: 4, 5: 9, 6: 26, 7: 101}    # simple matroids with n points, OEIS A002773
PROBABILITIES = (Fraction(1, 5), Fraction(1, 2), Fraction(4, 5))


def size(X):
    return bin(X).count('1')


def inside(X, Y):
    return X & ~Y == 0


def hyperplanes_of(A, hyper):
    """The hyperplanes of the restriction to the set A: the largest proper subsets of A of the form A & H."""
    cuts = {A & H for H in hyper} - {A}
    return [X for X in cuts if not any(X != Y and inside(X, Y) for Y in cuts)]


def is_simple(n, hyper):
    """No point lies in all hyperplanes, and for two points x, y some hyperplane contains x and not y."""
    for x in range(n):
        common = (1 << n) - 1
        for H in hyper:
            if H >> x & 1:
                common &= H
        if common != 1 << x:
            return False
    return True


def component(A, hyper, e):
    """The connected component of e in the restriction to A: two points are in the same component exactly if some
    hyperplane contains neither of them."""
    out = 1 << e
    for H in hyperplanes_of(A, hyper):
        if not H >> e & 1:
            out |= A & ~H
    return out


# ------------------------------------------------------------------ the list of all small matroids

def extensions(n, hyper):
    """All simple matroids on the points 0, ..., n that become (n, hyper) when the point n is removed. The new point is
    either outside the span of the others, or it is given by the set S of the old hyperplanes that will contain it
    (Crapo): if S contains two of the hyperplanes through a flat of the next lower rank, then it contains all of them."""
    new = 1 << n
    yield [H | new for H in hyper] + [new - 1]
    lower = sorted({F for H in hyper for F in hyperplanes_of(H, hyper)})
    bundles = [sum(1 << i for i, H in enumerate(hyper) if inside(F, H)) for F in lower]

    def close(S):
        again = True
        while again:
            again = False
            for b in bundles:
                if S & b != b and size(S & b) >= 2:
                    S |= b
                    again = True
        return S

    def choose(i, S, never):
        while S >> i & 1:
            i += 1
        if i == len(hyper):
            yield S
            return
        yield from choose(i + 1, S, never | 1 << i)
        T = close(S | 1 << i)
        if not T & never:
            yield from choose(i + 1, T, never)

    for S in choose(0, 0, 0):
        made = [H | new if S >> i & 1 else H for i, H in enumerate(hyper)]
        made += [F | new for F, b in zip(lower, bundles) if not S & b]
        if is_simple(n + 1, made):
            yield made


def kinds(n, hyper):
    """For every point the sizes of the hyperplanes through it, which do not depend on the names of the points."""
    return [tuple(sorted(size(H) for H in hyper if H >> x & 1)) for x in range(n)]


def same(n, A, kind_a, B, kind_b):
    """Is there a renaming of the points that turns A into B? The points 0, 1, ... of A get their new names one by one."""
    def go(names, code_a, code_b):
        x = len(names)
        if x == n:
            return True
        next_a = [2 * c + (H >> x & 1) for c, H in zip(code_a, A)]
        for y in range(n):
            if y not in names and kind_a[x] == kind_b[y]:
                next_b = [2 * c + (H >> y & 1) for c, H in zip(code_b, B)]
                if sorted(next_a) == sorted(next_b) and go(names + [y], next_a, next_b):
                    return True
        return False
    return go([], [0] * len(A), [0] * len(B))


def one_for_each_type(n, candidates):
    found = {}
    for hyper in candidates:
        kind = kinds(n, hyper)
        group = found.setdefault((len(hyper), tuple(sorted(kind))), [])
        if not any(same(n, hyper, kind, other, k) for other, k in group):
            group.append((hyper, kind))
    return [hyper for group in found.values() for hyper, _ in group]


# ------------------------------------------------------------------ the chain

def mean_steps(n, hyper, p):
    """The exact mean number of steps, straight from the rules of the chain."""
    a, b = p.numerator, p.denominator
    mean = {0: Fraction(0)}

    def steps(F):
        if F not in mean:
            chosen = {F: 1}         # chosen[X] / b^k is the chance that X is left after k of the hyperplanes were looked at
            below = hyperplanes_of(F, hyper)
            for H in below:
                after = {}
                for X, w in chosen.items():
                    after[X] = after.get(X, 0) + (b - a) * w
                    after[X & H] = after.get(X & H, 0) + a * w
                chosen = after
            everything, stay = b ** len(below), chosen.pop(F)
            mean[F] = (everything + sum(w * steps(X) for X, w in chosen.items())) / (everything - stay)
        return mean[F]
    return steps((1 << n) - 1)


def test_theorem(n, hyper, p):
    m = mean_steps(n, hyper, p)
    fewest = min(sum(1 for H in hyper if not H >> e & 1) for e in range(n))
    assert m >= 1 + (1 - p) ** fewest, 'lower bound'
    assert ((m - 1) * p / n) ** 2 <= (1 - p) ** (n + 1), 'Theorem 1.2'       # both sides squared, so no square roots
    return m


# ------------------------------------------------------------------ Proposition 1.4 and its proof

def test_point(n, hyper, e):
    """Proposition 1.4 for the point e, and the steps of its proof. Returns h, the number of hyperplanes without e."""
    E = (1 << n) - 1
    avoid = [H for H in hyper if not H >> e & 1]
    h = len(avoid)
    assert 2 * h >= n + 1, 'Proposition 1.4'
    for x in range(n):
        if x == e or len(hyperplanes_of(hyper[0], hyper)) == 0:
            continue
        # the component of e in M/x: the complements of the hyperplanes that contain x and not e
        E1 = 1 << e
        for H in avoid:
            if H >> x & 1:
                E1 |= E & ~H
        A, B = E1 | 1 << x, E & ~E1
        if B != 1 << x:                                                     # M/x is not connected, Case 1
            in_a, in_b = hyperplanes_of(A, hyper), hyperplanes_of(B, hyper)
            assert component(A, hyper, e) == A and component(B, hyper, x) == B, 'the two parts are connected'
            assert size(A) >= 3 and size(B) >= 3
            one = sum(1 for H in in_a if H >> x & 1 and not H >> e & 1)
            both = sum(1 for H in in_a if not H >> x & 1 and not H >> e & 1)
            assert both >= 1 and h == one + both * sum(1 for H in in_b if not H >> x & 1), 'Case 1'
        else:                                                               # M/x is connected, Case 2
            d = sum(1 for H in avoid if H >> x & 1)
            lines = set()
            for y in range(n):
                if y != x:
                    line = E
                    for H in hyper:
                        if H >> x & 1 and H >> y & 1:
                            line &= H
                    lines.add(line)
            assert 2 * d >= len(lines) + 1, 'Case 2, induction'
            for H in avoid:
                if not H >> x & 1:
                    assert len(lines) >= size(H) and d < h and size(H) < n - 1, 'Case 2, lines'
    return h


def test_lehman(n, hyper, e):
    """Remark 2.2: the complement of every hyperplane that contains e has the form given there, and so the
    number of all hyperplanes is at least n and at most h(h+1)/2."""
    E = (1 << n) - 1
    D = [E & ~H for H in hyper if not H >> e & 1]
    made = set()
    for i, X in enumerate(D):
        for Y in D[:i]:
            common = E
            for Z in D:
                if inside(Z, X | Y):
                    common &= Z
            made.add((X | Y) & ~common)
    assert all(E & ~H in made for H in hyper if H >> e & 1), "Lehman's theorem"
    assert n <= len(hyper) <= len(D) * (len(D) + 1) // 2


def known_equality(A, hyper, e):
    """Is the restriction to A with the point e one of the examples of Section 2.3?"""
    n, points = size(A), [x for x in range(A.bit_length()) if A >> x & 1]
    if n == 1:
        return True

    def line(x, y):
        """All points of A in the flat that x and y span."""
        out = A
        for H in hyper:
            if H >> x & 1 and H >> y & 1:
                out &= H
        return out
    if n == 2 ** rank(A, hyper) - 1 and all(size(line(x, y)) == 3 for x in points for y in points if x < y):
        return True                                                         # the points of a binary projective geometry
    rest = A & ~(1 << e)
    for x in points:
        if x != e and size(line(e, x)) == 3:
            z = (line(e, x) & ~(1 << e) & ~(1 << x)).bit_length() - 1
            X = component(rest, hyper, x)
            if not X >> z & 1 and known_equality(X, hyper, x) and known_equality(rest & ~X, hyper, z):
                return True
    return False


def rank(A, hyper):
    """The length of a chain of flats from A down to the empty set."""
    r = 0
    while A:
        A, r = hyperplanes_of(A, hyper)[0], r + 1
    return r


# ------------------------------------------------------------------ the three parts

def small_matroids():
    level = [[0]]                                                           # one point, its only hyperplane is empty
    for n in range(2, 8):
        level = one_for_each_type(n, (new for old in level for new in extensions(n - 1, old)))
        assert len(level) == KNOWN_NUMBERS[n], 'the list of matroids'
        connected = [hyper for hyper in level if component((1 << n) - 1, hyper, 0) == (1 << n) - 1]
        smallest, equal, largest = n, 0, [0] * len(PROBABILITIES)
        for hyper in connected:
            for e in range(n):
                h = test_point(n, hyper, e)
                test_lehman(n, hyper, e)
                assert (2 * h == n + 1) == known_equality((1 << n) - 1, hyper, e), 'Section 2.3'
                smallest, equal = min(smallest, h), equal + (2 * h == n + 1)
            largest = [max(m, test_theorem(n, hyper, p)) for m, p in zip(largest, PROBABILITIES)]
        if connected:
            print('N=%d: %3d matroids, %2d connected. Every point is outside at least %d hyperplanes, (N+1)/2 = %.1f, equality '
                  'for %2d points.' % (n, len(level), len(connected), smallest, (n + 1) / 2, equal))
            print('     Largest E: ' + ', '.join('%.4f (bound %.4f) for p = %s' % (m, 1 + n / float(p) * float(1 - p) ** (
                (n + 1) / 2), p) for m, p in zip(largest, PROBABILITIES)), flush=True)
    return level


def eight_points(level):
    tested = connected = 0
    for old in level:
        for hyper in extensions(7, old):
            tested += 1
            joined = 1                                  # the points that some hyperplane avoids together with the point 0
            for H in hyper:
                if not H & 1:
                    joined |= 255 & ~H
            if joined == 255:
                connected += 1
                for e in range(8):
                    assert 2 * sum(1 for H in hyper if not H >> e & 1) >= 9, 'Proposition 1.4'
    print('N=8: Proposition 1.4 on the %d connected ones among the %d matroids that arise from the %d with 7 points by one more point '
          '(every type occurs, many several times)' % (connected, tested, len(level)), flush=True)


def projective_geometries():
    print('Subspaces of the space of all 0-1 words of length r, N = 2^r - 1, p = 1/2 (rounded, only to look at)')
    half = Fraction(1, 2)
    for r in range(2, 6):
        n = 2 ** r - 1
        hyper = [sum(1 << (v - 1) for v in range(1, n + 1) if size(f & v) % 2 == 0) for f in range(1, n + 1)]
        assert is_simple(n, hyper)
        for p in PROBABILITIES:
            m, q = test_theorem(n, hyper, p), 1 - p
            top = n / p * q ** ((n + 1) // 2)
            assert 1 + top - n * (n - 1) / p * q ** (3 * (n + 1) // 4) <= m <= 1 + top, 'Theorem 1.2, second part'
            if p == half:
                print('  r=%d  N=%2d  E = %.7f  upper bound %.7f' % (r, n, m, 1 + top), flush=True)


def products():
    """Section 4: N points without any relation, the lattice of all subsets of a set with N elements."""
    for n in range(1, 7):
        hyper = [(1 << n) - 1 - (1 << x) for x in range(n)]
        for p in PROBABILITIES:
            q = 1 - p
            assert mean_steps(n, hyper, p) == sum((-1) ** (j + 1) * comb(n, j) / (1 - q ** j) for j in range(1, n + 1))
    line_and_point = [0b0111, 0b1001, 0b1010, 0b1100]
    for p in PROBABILITIES:
        assert is_simple(4, line_and_point) and mean_steps(4, line_and_point, p) > 1 / p
    print('Section 4: the mean for all subsets of a set with at most 6 elements agrees with the formula, and one extra point keeps '
          'the mean above 1/p')


def main():
    start = time.time()
    level = small_matroids()
    eight_points(level)
    projective_geometries()
    products()
    print('%.0f seconds' % (time.time() - start))
    print('CONFIRMED')


if __name__ == '__main__':
    main()
