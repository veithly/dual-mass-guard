# Dual mass guard

Check exact rational certificates limiting how much of the absolute output of
a linear sensor array can concentrate in a few coordinates. Standard library,
Python 3.10+. Input matrices and coefficients use integers or Fraction, never
floating point. This is a verifier, not a certificate search algorithm.

~~~pycon
>>> from fractions import Fraction as Q
>>> from itertools import combinations
>>> from dual_mass_guard import bound
>>> A = [[1]] * 5
>>> left = [[Q(1,5)] * 5]
>>> rows = [[Q(1,4)] * 4 + [0]] * 5
>>> bound(A, left, rows, {}, 2)
Fraction(1, 2)
>>> pair = {(i,j): ([Q(2,5)]*5, [0]*5) for i,j in combinations(range(5),2)}
>>> bound(A, left, rows, pair, 2)
Fraction(2, 5)

~~~

For an m-by-d matrix A, supply a d-by-m approximate left inverse T, an m-by-m
array of candidate dual coefficients for the original rows, and optionally a
dictionary mapping (i,j) with i < j to two length-m rows for the sum and
difference. Row indices start at zero. The result bounds the largest k absolute
entries divided by the L1 mass, over every nonzero real input. A result of one
is valid but may be uninformative.

If e is the maximum absolute column sum of I−TA and e<1, then
||u||₁ ≤ ||T||₁ ||Au||₁/(1−e). Any candidate row w for target r yields
the normalized bound ||w||∞ + ||r−wA||∞ ||T||₁/(1−e). Checking sum and
difference bounds a pair's total magnitude. To combine caps, fix a peak i of
size z. Another mass j is at most min(z, single[j], pair[i,j]−z). Between
breakpoints of these affine pieces, the sum of the k−1 largest permitted
other masses is convex (maximum of affine sums), so testing interval endpoints
suffices. Only pairs incident on the peak are used: this is an upper bound,
not necessarily the optimum.

Dense straightforward arithmetic is intended for small and moderate inputs;
peak evaluation may take O(m³ log m) rational operations. Run
`python -m unittest` and `python -m doctest README.md`. MIT license.
