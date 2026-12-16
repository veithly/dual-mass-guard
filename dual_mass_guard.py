"""Check rational certificates for the top-k mass of a real matrix image."""
from fractions import Fraction as Q


def _number(x):
    if type(x) not in (int, Q):
        raise TypeError("supply exact integers or Fractions")
    return Q(x)


def _vec(row, n):
    row = tuple(map(_number, row))
    if len(row) != n:
        raise ValueError("wrong row length")
    return row


def _mat(mat, n, d):
    rows = tuple(_vec(r, d) for r in mat)
    if len(rows) != n:
        raise ValueError("wrong number of rows")
    return rows


def _norm(mat):
    return max(sum(map(abs, col)) for col in zip(*mat))


def envelope(singles, pairs, k):
    """Optimize a sound peak-coordinate relaxation of certified mass caps."""
    caps = tuple(map(_number, singles))
    n = len(caps)
    if type(k) is not int or not 0 <= k <= n or min(caps, default=0) < 0:
        raise ValueError("nonnegative bounds and a valid budget required")
    edges = {}
    for (i, j), val in pairs.items():
        if type(i) is not int or type(j) is not int or not 0 <= i < j < n:
            raise ValueError("expected distinct ordered indices i < j")
        v = _number(val)
        if v < 0:
            raise ValueError("negative pair bound")
        edges[i, j] = edges[j, i] = v
    best = Q(0)
    if k == 0:
        return best
    for i, cap in enumerate(caps):
        others = [(c, edges.get((i, j), cap + c))
                  for j, c in enumerate(caps) if j != i]
        hi = min([cap] + [p for _, p in others])
        cuts = {Q(0), hi}
        for c, p in others:
            cuts.update((c, p/2, p-c))
        for z in cuts:
            if 0 <= z <= hi:
                rest = sorted((min(c, z, p-z) for c, p in others), reverse=True)
                best = max(best, z + sum(rest[:k-1]))
    return min(best, Q(1))


def bound(matrix, inverse, singles, pairs, k):
    """Return a verified upper bound for the selected fraction of L1 mass.

    Rows are output coordinates. Inverse is an approximate left inverse.
    Each singleton and pair target uses a candidate row of dual coefficients;
    pairs[(i,j)] contains two rows for the sum and the difference.
    """
    raw = tuple(tuple(row) for row in matrix)
    if not raw or not raw[0]:
        raise ValueError("empty matrix")
    n, d = len(raw), len(raw[0])
    A = _mat(raw, n, d)
    T = _mat(inverse, d, n)
    C = _mat(singles, n, n)
    columns = tuple(zip(*A))

    def project(w):
        return tuple(sum(a*b for a, b in zip(w, col)) for col in columns)

    error = _norm([[int(i == j) - v for j, v in enumerate(project(w))]
                   for i, w in enumerate(T)])
    if error >= 1:
        raise ValueError("left inverse does not certify injectivity")
    factor = _norm(T)/(1-error)

    def cap(target, w):
        residual = max(abs(a-b) for a, b in zip(target, project(w)))
        return max(map(abs, w)) + factor*residual

    single_caps = [cap(A[i], C[i]) for i in range(n)]
    pair_caps = {}
    for (i, j), rows in pairs.items():
        if type(i) is not int or type(j) is not int or not 0 <= i < j < n:
            raise ValueError("invalid pair")
        plus, minus = _mat(rows, 2, n)
        pair_caps[i, j] = max(
            cap([a+b for a, b in zip(A[i], A[j])], plus),
            cap([a-b for a, b in zip(A[i], A[j])], minus))
    return envelope(single_caps, pair_caps, k)
