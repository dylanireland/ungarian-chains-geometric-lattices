# Ungarian Markov chains on primitive geometric lattices

By Dylan Ireland, December 2026. Not peer reviewed. Corrections are welcome: please open an issue.

<!-- paper: add the Hexagon link here -->

Take a figure of points in which certain flat pieces are marked. Choose each piece with probability p, keep only
the points that lie in all chosen ones, and repeat this with the smaller figure until no point is left. How many
steps does it take?

This process is a case of the Ungarian Markov chain, which C. Defant and R. Li introduced in 2023 [1]. They
conjectured that for large figures that do not split into independent parts it takes hardly more than one step on
average. The paper in this repository, [paper.tex](paper.tex), proves the conjecture.

## An example

The Fano plane has seven points and seven lines with three points each, and any two points are on exactly one
line:

    1 2 3    1 4 5    1 6 7    2 4 6    2 5 7    3 4 7    3 5 6

At the start all seven points are there. In the first step every line is chosen with probability p. If only the
line 1 2 3 is chosen, these three points stay. If two lines are chosen, only the point stays that they have in
common. If three lines without a common point are chosen, nothing is left. If no line is chosen, nothing changes.

The pieces of a line are its single points. So in the next step 1, 2 and 3 are chosen or not, each with
probability p, and so on. For p = 1/2 it takes about 1.559 steps on average until no point is left.

Mathematicians call such a figure a simple matroid, the pieces its hyperplanes, and all sets that can be left
over its flats. The flats form a geometric lattice. The lattice is primitive if the matroid is connected, which
means that it does not split into independent parts.

## The result

For a connected simple matroid with N points the average number of steps E satisfies

    1 <= E <= 1 + (N/p) (1-p)^((N+1)/2).

For fixed p the last term becomes very small when N grows. For the figures that generalize the Fano plane (all
0-1 words of length r except 00...0, where a line consists of two words and their sum) it gets more and more exact.
With p = 1/2:

| r | N | E (rounded) | bound (rounded) |
| :-: | --: | --: | --: |
| 2 | 3 | 2 | 2.5 |
| 3 | 7 | 1.5590551 | 1.875 |
| 4 | 15 | 1.0935205 | 1.1171875 |
| 5 | 31 | 1.0009154 | 1.0009460 |

Connected is needed. If the figure has an extra point that has nothing to do with the others, this point alone
takes 1/p steps on average.

## The idea

A point is still there after the first step only if none of the hyperplanes that miss it was chosen. So one has
to show that many hyperplanes miss a given point. The paper proves that there are always at least (N+1)/2 of
them. In the Fano plane there are exactly 4 = (7+1)/2.

The proof is an induction on the number of points. In the main case it uses the double counting with which
J. G. Basterfield, L. M. Kelly and J. Conway showed that N points always determine at least N hyperplanes [2, 3].

## Check it

    python3 verify.py

This needs Python 3.8 or later, no other packages and about 20 seconds. The last line has to be CONFIRMED.
The program makes a list of all simple matroids with at most 7 points, computes E for the connected ones from the
rules in exact fractions, and compares it with the bound. It also counts for every point the hyperplanes that
miss it, for all matroids with at most 8 points, and tests the steps of the proof.

    python3 second_check.py

This takes about a quarter of a minute. It shares no code with the first program, works with vectors and graphs,
and computes E in another way. Both programs run on GitHub after every change.

The programs only cover small cases. That the statement holds for all matroids rests on the proof, which does not
use them.

## Earlier work and open questions

- The chain and the conjecture are from [1], Conjecture 9.3. Another conjecture of that paper, on permutations,
  was proved by E. Shen [4].
- For points and lines in a plane more was known. P. Erdős, J. C. Fowler, V. T. Sós and R. M. Wilson noted in 1985
  that at least N - sqrt(N) lines, rounded down, miss a given point, unless all points but one lie on a line. See
  the paper of K. Metsch [5].
- For connected matroids of any rank r, J. Oxley and S. Wang [6] proved that at least r hyperplanes miss a given point.
  They state it for circuits in the dual matroid. The bound (N+1)/2 of the paper is larger if N is at least 2r, and N can
  be much larger than r.
- A weaker bound, about sqrt(2N) hyperplanes in place of (N+1)/2, follows from a theorem of A. Lehman of 1964 and is also
  enough for the conjecture. The paper explains this.
- Open: Are the examples in Section 2.3 of the paper the only ones in which exactly (N+1)/2 hyperplanes miss a point?
  How many have to miss it if the rank of the matroid is given?

How the work was made is stated in the Acknowledgments of the paper.

1. C. Defant and R. Li, [Ungarian Markov chains](https://arxiv.org/abs/2301.08206), *Electronic Journal of
   Probability* 28 (2023), 1-39.
2. J. G. Basterfield and L. M. Kelly, [A characterization of sets of n points which determine n
   hyperplanes](https://doi.org/10.1017/S0305004100043243), *Proceedings of the Cambridge Philosophical Society* 64
   (1968), 585-588.
3. N. V. Ivanov, [The de Bruijn-Erdős-Hanani theorem](https://arxiv.org/abs/1705.08706), preprint, 2017.
4. E. Shen, [Tighter bounds on the expected absorbing time of Ungarian Markov
   chains](https://arxiv.org/abs/2405.11728), preprint, 2024.
5. K. Metsch, [How many lines must miss d points in a linear space](https://doi.org/10.1002/jcd.20116), *Journal of
   Combinatorial Designs* 14 (2006), 441-450.
6. J. Oxley and S. Wang, [Dependencies among dependencies in matroids](https://doi.org/10.37236/8742), *Electronic Journal
   of Combinatorics* 26(3) (2019), P3.46, Lemma 13.

The paper has the full list of references.

## License and citation

Programs: MIT License. Paper and text: CC BY 4.0. See [LICENSE](LICENSE) and
[LICENSE-TEXT.md](LICENSE-TEXT.md). To cite this work, use [CITATION.cff](CITATION.cff) or the "Cite this
repository" button on GitHub.
