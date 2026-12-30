#!/usr/bin/env python3
"""Exact checks for free two-step Lie algebras and alternating pencils.

Run with Python 3.9 or newer, without optimization. The accompanying paper
proves the universal statements. This program computes the coefficient
identities and linear systems in dimension five, the central quotient
example and selected pencil constructions. It does not prove the degree
bounds or classify centralizers.

Only the Python standard library is used. All subscripts here start at zero.
A polynomial is a sparse integer linear combination of sorted tuples of variable
indices. An empty tuple is the monomial 1. Different tests use disjoint local
interpretations of the indices. All rank computations are over Q.
"""
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
from math import gcd, lcm, prod


def accumulate(row, key, value):
    value += row.get(key, 0)
    if value:
        row[key] = value
    else:
        row.pop(key, None)


class Poly(dict):
    """Pure operations. Coefficients equal to zero are never stored."""

    def __add__(self, other):
        out = Poly(self)
        if isinstance(other, int):
            accumulate(out, (), other)
        else:
            for m, c in other.items():
                accumulate(out, m, c)
        return out

    __radd__ = __add__

    def __neg__(self):
        return Poly((m, -c) for m, c in self.items())

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        if isinstance(other, int):
            return Poly((m, c * other) for m, c in self.items()) if other else Poly()
        out = Poly()
        for a, c in self.items():
            for b, d in other.items():
                accumulate(out, tuple(sorted(a + b)), c * d)
        return out

    __rmul__ = __mul__

    def partial(self, i):
        out = Poly()
        for m, c in self.items():
            if i in m:
                j = m.index(i)
                out[m[:j] + m[j + 1:]] = c * m.count(i)
        return out

    def at(self, point):
        return sum(c * prod(point[i] for i in m) for m, c in self.items())


def variable(i):
    return Poly({(i,): 1})


def total(entries):
    return sum(entries, Poly())


class Span:
    """Sparse fraction-free row echelon basis.

    If the first nonzero column already has pivot b, replace row R, whose
    entry there is a, by (b R - a P)/gcd(a,b). Both elimination and removal
    of integer content preserve the growing row span over Q. No rounding,
    bounds on minors, or assumptions on reduction mod a prime are used.
    """

    def __init__(self):
        self.pivots = {}

    def insert(self, entries):
        row = {j: x for j, x in entries.items() if x}
        while row:
            col = min(row)
            pivot = self.pivots.get(col)
            a = row[col]
            if pivot is None:
                content = gcd(*row.values())
                factor = content if a > 0 else -content
                self.pivots[col] = {j: v // factor for j, v in row.items()}
                return
            b = pivot[col]
            common = gcd(a, b)
            multiplier = b // common
            if multiplier != 1:
                row = {j: multiplier * v for j, v in row.items()}
            for j, val in pivot.items():
                accumulate(row, j, -(a // common) * val)

    def __len__(self):
        return len(self.pivots)


def rank(rows):
    span = Span()
    for row in rows:
        span.insert(row)
    return len(span)


def dot(row, col):
    return sum(row.get(j, 0) * val for j, val in col.items())


def parity(n):
    return -1 if n % 2 else 1


def orientation(indices):
    """Sign for sorting exterior factors, with zero for repetitions."""
    if len(set(indices)) < len(indices):
        return 0
    return parity(sum(i > j for i, j in combinations(indices, 2)))


I = range(5)
EDGES = tuple(combinations(I, 2))
Z = {p: variable(i) for i, p in enumerate(EDGES)}
CUBICS = tuple(combinations_with_replacement(range(10), 3))


def entry(form, i, j):
    if i == j:
        return Poly()
    return form.get((i, j), Poly()) if i < j else -form.get((j, i), Poly())


def radical(z):
    """Compute R by collecting Z wedge Z, including both orders of factors."""
    twice = [Poly() for _ in I]
    for p, q in product(EDGES, repeat=2):
        missing = set(I).difference(p + q)
        if len(missing) == 1:
            i, = missing
            twice[i] += orientation((i,) + p + q) * z[p] * z[q]
    assert all(c % 2 == 0 for f in twice for c in f.values())
    return [Poly((m, c // 2) for m, c in f.items()) for f in twice]


def pfaffian4(z, indices):
    a, b, c, d = indices
    return z[a, b] * z[c, d] - z[a, c] * z[b, d] + z[a, d] * z[b, c]


def check_radical_and_charts():
    r = radical(Z)
    for i in I:
        assert r[i] == parity(i) * pfaffian4(Z, [j for j in I if j != i])
        assert not total(entry(Z, i, j) * r[j] for j in I)
    # Take r and the six free entries as indeterminates. Clear the chart
    # denominator by testing the form H = r_i Z, so R(H) = r_i^2 R(Z).
    t = [variable(10 + i) for i in I]
    for i in I:
        others = [j for j in I if j != i]
        h = {p: t[i] * Z[p] for p in combinations(others, 2)}
        for j in others:
            missing = -total(t[k] * entry(Z, k, j) for k in others)
            h[min(i, j), max(i, j)] = missing if i < j else -missing
        for j in I:
            assert not total(t[k] * entry(h, k, j) for k in I)
        factor = parity(i) * t[i] * pfaffian4(Z, others)
        assert radical(h) == [factor * s for s in t]
    print("Pfaffian: 5 signed minors, ZR = 0, all 5 symbolic charts")


# Multivectors have increasing exterior tuples as keys and Poly values.
def combine(*terms):
    out = {}
    for mv in terms:
        for blade, coeff in mv.items():
            accumulate(out, blade, coeff)
    return out


def scale(c, mv):
    return {p: c * a for p, a in mv.items() if c and a}


def prepend(i, mv):
    return {tuple(sorted((i,) + p)): orientation((i,) + p) * a
            for p, a in mv.items() if i not in p}


def insert_covector(i, mv):
    return {p[:p.index(i)] + p[p.index(i) + 1:]: parity(p.index(i)) * a
            for p, a in mv.items() if i in p}


def derive(i, mv):
    return {p: d for p, a in mv.items() if (d := a.partial(i))}


def wedge_r(mv):
    return combine(*(scale(variable(i), prepend(i, mv)) for i in I))


def delta(mv, start=0):
    return combine(*(insert_covector(i, derive(start + i, mv)) for i in I))


def check_delta():
    tests = 0
    for mon, pair in product(combinations_with_replacement(I, 2), EDGES):
        s = {pair: Poly({mon: 1})}
        first = combine(*(insert_covector(i, prepend(i, s)) for i in I))
        euler = combine(*(scale(variable(i), derive(i, s)) for i in I))
        assert first == scale(3, s)
        assert euler == scale(2, s)
        assert delta(wedge_r(s)) == combine(scale(5, s), scale(-1, wedge_r(delta(s))))
        tests += 1
    assert tests == 150
    print("Euler contraction: all 150 basis tensors, contributions 3 + 2 = 5")


def check_action():
    """Direct tests on a four-space in the ordered basis of two-covectors."""
    J = range(4)
    pairs = tuple(combinations(J, 2))
    # N = B* on covectors. Build the infinitesimal action by acting on
    # one factor at a time, recording the sign of each ordered output.
    def action(N):
        out = []
        for i, j in pairs:
            row = {}
            for k in J:
                for p, c in [((k, j), N[k, i]), ((i, k), N[k, j])]:
                    accumulate(row, tuple(sorted(p)), orientation(p) * c)
            out.append(row)
        return out

    N = {(i, j): variable(4 * i + j) for i, j in product(J, repeat=2)}
    N2 = {(i, j): total(N[i, h] * N[h, j] for h in J)
          for i, j in product(J, repeat=2)}
    tr = total(N[i, i] for i in J)
    cols = action(N)
    assert rank(a for col in cols for a in col.values()) == 16
    for p, q in product(range(6), repeat=2):
        left = total(orientation(b + pairs[q]) * c for b, c in cols[p].items())
        right = total(orientation(pairs[p] + b) * c for b, c in cols[q].items())
        assert left + right == orientation(pairs[p] + pairs[q]) * tr
    for (i, j), col in zip(pairs, cols):
        square = {}
        for b, c in col.items():
            for t, d in cols[pairs.index(b)].items():
                accumulate(square, t, c * d)
        for k, l in pairs:
            pure = total(orientation((m, j)) * N2[m, i] for m in J
                         if sorted((m, j)) == [k, l])
            pure += total(orientation((i, m)) * N2[m, j] for m in J
                          if sorted((i, m)) == [k, l])
            mixed = 2 * (N[k, i] * N[l, j] - N[l, i] * N[k, j])
            assert square.get((k, l), Poly()) == pure + mixed
    chain = action({p: int(p in {(0, 1), (1, 2)}) for p in N})
    assert chain[pairs.index((1, 2))] == {(0, 2): 1}
    assert chain[pairs.index((0, 2))] == {(0, 1): 1}
    # Square the induced operator for all five nilpotent Jordan types.
    ranks = []
    for sizes in ((4,), (3, 1), (2, 2), (2, 1, 1), (1, 1, 1, 1)):
        links, start = set(), 0
        for size in sizes:
            links.update((i, i + 1) for i in range(start, start + size - 1))
            start += size
        first = action({p: int(p in links) for p in N})
        squares = []
        for col in first:
            second = {}
            for p, a in col.items():
                for q, b in first[pairs.index(p)].items():
                    accumulate(second, q, a * b)
            squares.append(second)
        ranks.append(rank(squares))
    assert ranks == [3, 2, 1, 0, 0]
    print("Quotient action: rank 16, trace, square, Jordan square ranks 3, 2, 1, 0, 0")


def constraint_rows():
    """Rows on all 10 * 220 cubic coefficients. No choice of sample points.

    Substitute Z = u wedge v to impose the entire rank-two cone. Separately
    multiply by the generic two-form and read every quartic four-form row.
    """
    u = [variable(i) for i in I]
    v = [variable(5 + i) for i in I]
    decomposable = [u[i] * v[j] - u[j] * v[i] for i, j in EDGES]
    restrictions, wedges = {}, {}
    for mon in CUBICS:
        value = prod(decomposable[i] for i in mon)
        for p in EDGES:
            key = (p, mon)
            for term, c in value.items():
                restrictions.setdefault((p, term), {})[key] = c
            for j, q in enumerate(EDGES):
                sign = orientation(q + p)
                if sign:
                    row = (tuple(sorted(q + p)), tuple(sorted((j,) + mon)))
                    accumulate(wedges.setdefault(row, {}), key, sign)
    # For each component, quartics using only the four edges incident
    # to its omitted index give identically empty equation rows.
    assert len(CUBICS) == 220 and len(wedges) == 5 * (715 - 35)
    return restrictions, wedges


def trace_and_cubic_columns():
    """Basis tensors T(e_a,e_b)=e_k, a<b, completed by alternation."""
    R = radical(Z)
    traces, cubics = [], []
    labels = tuple((a, b, k) for a, b in EDGES for k in I)
    for a, b, k in labels:
        trace = {}
        if k == b:
            trace[a] = 1
        if k == a:
            trace[b] = -1
        traces.append(trace)
        acts = [R[a] * int(i == b) - R[b] * int(i == a) for i in I]
        # Both terms in D_T tested in their original argument order.
        column = {}
        for i, j in EDGES:
            f = acts[i] * entry(Z, k, j) + acts[j] * entry(Z, i, k)
            for m, c in f.items():
                assert len(m) == 3 and max(m) < 10
                column[((i, j), m)] = c
        cubics.append(column)
    return labels, traces, cubics


def check_cubic_space():
    low, wedge = constraint_rows()
    equations = Span()
    for row in low.values():
        equations.insert(row)
    n1 = len(equations)
    for row in wedge.values():
        equations.insert(row)
    n2 = len(equations)
    n = len(EDGES) * len(CUBICS)
    assert (n, n1, n2 - n1, n - n2) == (2200, 1750, 405, 45)
    print("Cubic equations over Q: 2200 columns, ranks 1750 + 405 = 2155, nullity 45")

    labels, traces, cubics = trace_and_cubic_columns()
    assert len(labels) == 50 and rank(traces) == 5
    joint = [c.copy() for c in cubics]
    for c, t in zip(joint, traces):
        for i, value in t.items():
            c[((-1, i), ())] = value
    assert rank(cubics) == rank(joint) == 50

    def linear_combination(cols, weights):
        out = {}
        for ix, factor in weights.items():
            for key, c in cols[ix].items():
                accumulate(out, key, c * factor)
        return out

    # Project to trace zero without division: T -> 4T - section(tr T).
    # Derive the section entries directly from l(a)e_b - l(b)e_a.
    free_tensors, projected = [], []
    for j, t in enumerate(traces):
        weights = {j: 4}
        for i, (a, b, k) in enumerate(labels):
            value = (k == b) * t.get(a, 0) - (k == a) * t.get(b, 0)
            accumulate(weights, i, -value)
        assert not linear_combination(traces, weights)
        free_tensors.append(weights)
        image = linear_combination(cubics, weights)
        assert all(dot(row, image) == 0 for row in low.values())
        assert all(dot(row, image) == 0 for row in wedge.values())
        projected.append(image)
    assert rank(free_tensors) == rank(projected) == 45
    print("T over Q: trace rank 5, joint rank 50, restricted D_T rank 45, constraints zero")

    # Exhibit a member of the linear space that fails decomposability.
    example = {labels.index((0, 4, 0)): -1, labels.index((1, 4, 1)): 1}
    assert not linear_combination(traces, example)
    image = linear_combination(cubics, example)
    assert all(dot(row, image) == 0 for row in low.values())
    assert all(dot(row, image) == 0 for row in wedge.values())
    point = [int(p in {(0, 2), (1, 3)}) for p in EDGES]
    value = {}
    for (p, m), c in image.items():
        accumulate(value, p, c * prod(point[i] for i in m))
    assert value == {(0, 2): -1, (1, 3): 1}
    assert sum(orientation(p + q) * value[p] * value[q]
               for p, q in product(value, repeat=2)) == 2
    print("Negative control: trace-free tensor, exterior square coefficient +2")
    return labels, traces, cubics


def check_family():
    x = [variable(10 + i) for i in I]
    R = radical(Z)
    family = list(Z.values()) + [
        x[0],
        Z[0, 2] * x[1] - Z[0, 1] * x[2],
        total(x[i] * R[i] for i in I),
    ]
    assert [max(map(len, f)) for f in family] == [1] * 11 + [2, 3]
    jacobian = [[f.partial(i) for i in range(15)] for f in family]
    count = 0
    for df, dg in combinations(jacobian, 2):
        bracket = total(Z[i, j] * (df[10+i] * dg[10+j] - df[10+j] * dg[10+i])
                        for i, j in EDGES)
        assert not bracket
        count += 1
    assert count == 78
    df, dg, dh = [row[10:] for row in jacobian[-3:]]
    assert dh == R
    assert minors(df, dg, dh)[0, 2, 4] == -Z[0, 1] * R[4]
    point = [int(p in {(0, 1), (2, 3)}) for p in EDGES] + [0] * 5
    rows = [dict(enumerate(f.at(point) for f in row)) for row in jacobian]
    assert rank(rows) == 13
    columns = list(range(10)) + [10, 12, 14]
    minor = [[row[c] for c in columns] for row in rows]
    assert all(not minor[i][j] for i in range(13) for j in range(13) if i != j)
    assert prod(minor[i][i] for i in range(13)) == -1
    assert rank(rows[:12]) == 12 and rank(rows[:11]) == 11
    print("Family: 78 zero brackets, ranks 11, 12, 13, minor -z12 R5 = -1 at Z_*")


def basis(i):
    return [Poly() + int(i == j) for j in I]


def add(x, y):
    return [a + b for a, b in zip(x, y)]


def times(s, x):
    return [s * a for a in x]


def exterior2(x, y):
    return {(i, j): x[i] * y[j] - x[j] * y[i] for i, j in EDGES}


def arbitrary_tensor():
    coeff = {p: [variable(5*j + k) for k in I] for j, p in enumerate(EDGES)}
    alpha_coeff = {p: variable(50+j) for j, p in enumerate(EDGES)}

    def T(x, y):
        wedge = exterior2(x, y)
        return [total(wedge[p] * coeff[p][k] for p in EDGES) for k in I]

    def alpha(x, y):
        wedge = exterior2(x, y)
        return total(wedge[p] * alpha_coeff[p] for p in EDGES)

    return T, alpha


def check_square():
    """Polynomial certificates with 50 independent T and 10 alpha entries.

    H(x,y) = 0 is the radial square hypothesis. Each calculation below is
    an identity in the free coefficients, before imposing H = 0.
    """
    T, alpha = arbitrary_tensor()

    def H(x, y):
        return add(T(x, T(x, y)), times(-alpha(x, y), x))

    for i, j in EDGES:
        r, y = basis(i), basis(j)
        w, a = T(r, y), alpha(r, y)
        assert w == times(-1, T(y, r)) and a == -alpha(y, r)
        for z, error in [(r, times(-1, H(r, y))), (y, H(y, r))]:
            # Modulo H, w acts by -a on BOTH r,y. Compute the residual
            # of the squared eigenvalue and eliminate the unknown radial term.
            residual = add(T(w, z), times(a, z))
            assert residual == error
            squared = add(T(w, residual), times(-a, residual))
            assert squared == add(T(w, T(w, z)), times(-a*a, z))
            diff = add(H(w, z), times(-1, squared))
            assert diff == add(times(a*a, z), times(-alpha(w, z), w))
            certificate = add(T(diff, w), times(a*a, residual))
            assert certificate == times(a*a*a, z)
        # If T(r,y)=r, then T_y^2 r = r. This is impossible once H=alpha=0.
        d = add(w, times(-1, r))
        assert add(T(y, T(y, r)), times(-1, r)) == add(d, times(-1, T(y, d)))
    print("Radial square: both -a signs, a^3 z certificate on 10 pairs, rank obstruction")


def check_image():
    """Show all T(x,y) land in kv if v = T(p,q) is nonzero.

    Verify signed ideal identities in the formal tensor entries. Choose p,q
    from the basis with T(p,q) nonzero, then permute them to the first two
    positions. We allow all x,y in the basis, even with repeated indices.
    """
    T, _ = arbitrary_tensor()
    p, q = basis(0), basis(1)
    v = T(p, q)

    def minors(s, x, y):
        return exterior2(T(s, x), T(s, y))

    count = 0
    for i, j in product(I, repeat=2):
        x, y = basis(i), basis(j)
        u, c, b = T(x, q), T(p, y), T(x, y)
        vu, vc = minors(q, p, x), minors(p, q, y)
        assert vu == exterior2(v, u) and vc == exterior2(v, c)
        main = minors(add(x, p), q, y)
        first, second = minors(x, q, y), minors(p, q, y)
        vb, uc = exterior2(v, b), exterior2(u, c)
        for k, l in EDGES:
            pair = k, l
            mixed = main[pair] - first[pair] - second[pair]
            assert mixed == vb[pair] + uc[pair]
            for m in I:
                # Right side consists entirely of multiples of rank-one minors.
                cert = (v[m] * mixed - entry(vu, m, k) * c[l]
                        + entry(vu, m, l) * c[k] - u[m] * vc[pair])
                assert v[m] * vb[pair] == cert
                count += 1
    assert count == 1250
    print("Common image line: 1250 coefficient identities from rank-one minors")


def check_split():
    """Solve the full mixed and pure coefficient equations on a four-space."""
    J = range(4)
    pairs = tuple(combinations(J, 2))
    eta = [variable(i) for i in J]
    zeta = {p: variable(4+i) for i, p in enumerate(pairs)}
    variables = eta + list(zeta.values())
    # Column (i,j) of the 4-by-10 array [P Q] contributes eta_i times
    # the jth input to the polynomial eta(P eta + Q zeta).
    rows = {}
    for i, j in product(J, range(10)):
        for mon, a in (eta[i] * variables[j]).items():
            rows.setdefault(mon, {})[i, j] = a
    pure, mixed = [], []
    for (i, j), row in rows.items():
        if j < 4:
            if i == j:
                assert row == {(i, i): 1}
            else:
                assert row == {(i, j): 1, (j, i): 1}
            pure.append(row)
        else:
            assert row == {(i, j): 1}
            mixed.append(row)
    assert rank(mixed) == 24 and rank(pure) == 10 and rank(rows.values()) == 34
    kernels = [{(i, j): 1, (j, i): -1} for i, j in pairs]
    assert rank(kernels) == 40 - 34
    assert all(not dot(row, kernel) for row in rows.values() for kernel in kernels)

    # Two independent generic skew matrices and arbitrary components along v.
    def projected(start):
        skew = {p: variable(start+j) for j, p in enumerate(pairs)}
        return [total(entry(skew, i, j) * eta[j] for j in J) for i in J]

    u, t = projected(10), projected(16)
    extended = [variable(22)] + u, [variable(23)] + t
    form = {(0, i+1): eta[i] for i in J}
    form.update({(i+1, j+1): zeta[i, j] for i, j in pairs})
    full = total(form[p] * c for p, c in exterior2(*extended).items())
    assert full
    for k, (i, j) in enumerate(pairs):
        assert full.partial(4+k) == u[i] * t[j] - u[j] * t[i]
    assert all(sum(4 <= h < 10 for h in mon) == 1 for mon in full)
    print("Split: Q=0 (24), P skew (10), kernel 6, all 6 projected minors")


def check_exterior_diagnostic():
    """Supplement only. Recompute the three ranks of the linear relaxation.

    Retain the full first map in F tensor Z(G,H). A column has a block for
    these cyclic equations, then the restriction of its cubic minor to the
    rank-two cone, then the unconstrained cubic minor. Ordered elimination
    counts the rank increments on successive kernels.
    """
    u = [variable(i) for i in I]
    v = [variable(5 + i) for i in I]
    edges = {p: j for j, p in enumerate(EDGES)}
    minors = [u[i] * v[j] - u[j] * v[i] for i, j in EDGES]
    substitutions = {m: prod(minors[i] for i in m) for m in CUBICS}
    maps = tuple(product(I, range(10)))
    span, count = Span(), 0
    for triple in combinations(maps, 3):
        count += 1
        col = {}
        for h in range(3):
            f = triple[h]
            i, a = triple[(h+1) % 3]
            j, b = triple[(h+2) % 3]
            if i != j:
                mon = tuple(sorted((a, b, edges[min(i, j), max(i, j)])))
                accumulate(col, (0, f, mon), 1 if i < j else -1)
        indices = tuple(f[0] for f in triple)
        if len(set(indices)) == 3:
            pair = tuple(sorted(set(I).difference(indices)))
            sign = orientation(indices + pair)
            mon = tuple(sorted(f[1] for f in triple))
            col[2, pair, mon] = sign
            for m, c in substitutions[mon].items():
                col[1, pair, m] = sign * c
        span.insert(col)
    sizes = [sum(key[0] == block for key in span.pivots) for block in range(3)]
    assert count == 19600 and sizes == [9530, 50, 45]
    print("Diagnostic only: 19600 exterior columns, rank increments 9530, 50, 45")


def check_moving_pair():
    """Extra stress test, isolated from the proof and all earlier checks."""
    e = [basis(i) for i in I]
    r, s = Z[3, 4], Z[0, 2]
    p = [Z[i, 3] for i in range(3)]
    q = [Z[i, 4] for i in range(3)]

    def correction(i):
        return add(times(-q[i], e[3]), times(p[i], e[4]))

    F = add(add(times(r, e[1]), correction(1)), times(s, e[0]))
    G = correction(0)

    assert not pairing(F, G)
    observed = []
    for support in [{(3, 4), (0, 3), (1, 2)}, {(3, 4), (0, 4), (0, 2)}]:
        z = [int(edge in support) for edge in EDGES]
        assert any(t.at(z) for t in radical(Z))
        observed.extend(dict(enumerate(t.at(z) for t in vec)) for vec in (F, G))
    assert rank(observed) == 4
    # Stack all coefficients of the two brackets. Each column represents
    # one possible constant or linear input to the third gradient.
    for inputs, target in [([Poly() + 1], 5), (list(Z.values()), 48)]:
        columns = []
        for v, m in product(e, inputs):
            H = times(m, v)
            columns.append({(i, mon): c for i, A in enumerate([F, G])
                            for mon, c in pairing(A, H).items()})
        assert rank(columns) == target
    print("Moving pair: disjoint spans, extension ranks 5/5 and 48/50")


# Shared operations for the independent kernel, lift and extension checks.
ONE = Poly({(): 1})
VOLUME = {tuple(I): ONE}
INDEX = {p: j for j, p in enumerate(EDGES)}
R = radical(Z)
BASE = [int(p in {(0, 1), (2, 3)}) for p in EDGES] + [0] * 5


def variables(start, count=5):
    return [variable(start + i) for i in range(count)]


def substitute(f, images, cache=None):
    """Replace variables simultaneously. A cache belongs to one substitution."""
    if cache is None:
        cache = {}
    result = Poly()
    for m, c in f.items():
        if m not in cache:
            cache[m] = prod((images[i] if i in images else variable(i) for i in m),
                            start=ONE)
        for term, value in cache[m].items():
            accumulate(result, term, c * value)
    return result


def exact_divide(f, divisor):
    assert all(c % divisor == 0 for c in f.values())
    return Poly((m, c // divisor) for m, c in f.items())


def cancel_variable(f, index, power=1):
    out = Poly()
    for m, c in f.items():
        assert m.count(index) >= power
        pos = m.index(index)
        out[m[:pos] + m[pos + power:]] = c
    return out


def coefficient(f, index, degree):
    block = Poly((m, c) for m, c in f.items() if m.count(index) == degree)
    return cancel_variable(block, index, degree) if degree else block


def wedge(left, right):
    out = {}
    for a, f in left.items():
        for b, g in right.items():
            sign = orientation(a + b)
            if sign:
                accumulate(out, tuple(sorted(a + b)), sign * f * g)
    return out


def contract(vec, form):
    return combine(*(scale(s, insert_covector(i, form)) for i, s in enumerate(vec)))


def as_form(vec):
    return {(i,): a for i, a in enumerate(vec) if a}


def flatten(form):
    return {(p, m): c for p, f in form.items() for m, c in f.items()}


def pairing(x, y, form=Z):
    return total(f * (x[i] * y[j] - x[j] * y[i]) for (i, j), f in form.items())


def minors(x, y, z):
    return wedge(wedge(as_form(x), as_form(y)), as_form(z))


def nullspace(columns):
    """Kernel of a list of sparse integer columns over Q.

    Back-substitute once per free column, clear denominators, then check
    every output vector against the original equations.
    """
    rows = {}
    for i, col in enumerate(columns):
        for label, c in col.items():
            if c:
                rows.setdefault(label, {})[i] = c
    span = Span()
    for row in rows.values():
        span.insert(row)
    result = []
    for free in sorted(set(range(len(columns))) - set(span.pivots)):
        v = {free: Fraction(1)}
        for i in sorted(span.pivots, reverse=True):
            pivot = span.pivots[i]
            value = -sum(c * v.get(j, 0) for j, c in pivot.items())
            if value:
                v[i] = Fraction(value, pivot[i])
        den = lcm(*(x.denominator for x in v.values()))
        vector = {j: x.numerator * (den // x.denominator) for j, x in v.items()}
        assert all(dot(row, vector) == 0 for row in rows.values())
        result.append(vector)
    assert len(result) == len(columns) - len(span)
    return result


def check_reduction():
    """Check homogenization and the volume identities with formal vectors."""
    a, b, f, g, h = [variables(i) for i in (10, 15, 20, 25, 30)]
    t, ell = variable(35), variable(36)
    whole = t * pairing(add(a, times(t, f)), add(b, times(t, g)))
    c1, c2, c3 = pairing(a, b), pairing(a, g) + pairing(f, b), pairing(f, g)
    assert [coefficient(whole, 35, k) for k in (1, 2, 3)] == [c1, c2, c3]
    F, G = add(times(ell, a), f), add(times(ell, b), g)
    assert pairing(F, G) == ell * ell * c1 + ell * c2 + c3
    assert [substitute(p, {36: ONE}) for p in F] == add(a, f)
    d = contract(h, contract(g, contract(f, VOLUME)))
    assert not wedge(d, d) and all(not contract(v, d) for v in (f, g, h))
    cyclic = add(times(c3, h), add(times(pairing(g, h), f), times(pairing(h, f), g)))
    assert wedge(Z, d) == contract(cyclic, VOLUME)
    # At a rank-two form, keep two differentials unrestricted. The first
    # variation on two independent radical values must be the free Y_34.
    pencil = {p: int(p == (0, 1)) + t * z for p, z in Z.items()}
    lhs = pairing(add(basis(2), times(t, f)), add(basis(3), times(t, g)), pencil)
    assert coefficient(lhs, 35, 1) == Z[2, 3]
    print("Reduction: common homogenization, volume identities, rank-two derivative")


def cubic_from_chart():
    """Find the cubic kernel without using a trace-free tensor."""
    u = [ONE, Poly()] + variables(10, 3)
    v = [Poly(), ONE] + variables(13, 3)
    chart = wedge(as_form(u), as_form(v))
    images = [prod(chart[EDGES[j]] for j in m) for m in CUBICS]
    relations = nullspace(images)
    scalars = [Poly((CUBICS[j], c) for j, c in rel.items()) for rel in relations]
    assert rank(images) == 175 and len(scalars) == rank(scalars) == 45
    # Confirm each chart relation on the entire cone of simple two-forms.
    cone = wedge(as_form(variables(10)), as_form(variables(15)))
    repl = {INDEX[p]: f for p, f in cone.items()}
    cache = {}
    assert all(not substitute(q, repl, cache) for q in scalars)
    sources = [{pair: q} for pair in EDGES for q in scalars]
    columns = [flatten(wedge(Z, form)) for form in sources]
    kernel = nullspace(columns)
    assert (len(columns), rank(columns), len(kernel)) == (450, 405, 45)
    # One free parameter per kernel vector. The factor two clears possible
    # halves in the inverse action on the four-dimensional quotient.
    d = combine(*(scale(2 * c * variable(20 + i), sources[j])
                  for i, row in enumerate(kernel) for j, c in row.items()))
    assert not wedge(Z, d)
    assert rank(flatten(derive(20 + i, d)) for i in range(45)) == 45
    print("Independent chart: 220 - 175 = 45 scalar cubics, 450 - 405 = 45 maps")
    return d


def tensor_value(tensor, r, y):
    return [pairing(r, y, component) for component in tensor]


def tensor_matrix(tensor, r):
    # Matrix stored by columns, so column j represents T(r,e_j).
    return [tensor_value(tensor, r, basis(j)) for j in I]


def tensor_cubic(tensor):
    cols = tensor_matrix(tensor, R)
    return {p: f for p in EDGES
            if (f := pairing(cols[p[0]], basis(p[1])) + pairing(basis(p[0]), cols[p[1]]))}


def trace_free_tensor(labels, traces, cubics):
    kernel = nullspace(traces)
    assert len(kernel) == 45
    tensor = [{} for _ in I]
    d = {p: Poly() for p in EDGES}
    for i, v in enumerate(kernel):
        for j, c in v.items():
            a, b, k = labels[j]
            parameter = c * variable(20 + i)
            accumulate(tensor[k], (a, b), parameter)
            for (p, m), coefficient_ in cubics[j].items():
                d[p] += coefficient_ * parameter * Poly({m: 1})
    mat = tensor_matrix(tensor, variables(10))
    assert not total(mat[j][j] for j in I)
    assert tensor_cubic(tensor) == d and not wedge(Z, d)
    assert rank(flatten(derive(i, d)) for i in range(20, 65)) == 45
    return tensor, d


def chart_section(d, pivot):
    """Recover the polynomial bivector s_y from one denominator-cleared chart.

    Variables 0..9 are entries of the alternating form, 10..14 represent
    r, 15..19 represent y, and 20..64 are the independent parameters of D.
    """
    r, y = variables(10), variables(15)
    ids = [a for a in I if a != pivot]
    edges = tuple(combinations(ids, 2))
    s = r[pivot]
    # Use H = s Z on the chart. Its six independent entries are s Y_ab.
    H = {p: s * Z[p] for p in edges}
    for j in ids:
        value = total(r[b] * entry(Z, j, b) for b in ids)
        H[tuple(sorted((pivot, j)))] = value if pivot < j else -value
    pf = pfaffian4(Z, ids)
    assert not contract(r, H)
    assert radical(H) == times(parity(pivot) * s * pf, r)
    cache = {}
    repl = {INDEX[p]: f for p, f in H.items()}
    restricted = {p: substitute(g, repl, cache) for p, g in d.items()}
    assert not contract(r, restricted)

    # The restriction is (-1)^pivot Pf(Y) times s^2 M_r(Y) in our
    # zero-based convention. Recover it using only Y_a^2 Y_complement.
    M = {}
    for e in edges:
        M[e] = Poly()
        for a in edges:
            b = tuple(j for j in ids if j not in a)
            c = coefficient(coefficient(restricted[e], INDEX[a], 2), INDEX[b], 1)
            M[e] += parity(pivot) * orientation(a + b) * c * Z[a]
        assert restricted[e] == parity(pivot) * pf * M[e]

    # Invert the action on two-forms and reapply it to every entry.
    B = {}
    for a, i in product(ids, repeat=2):
        twice = total((1 if a < b else -1) *
                      entry(M, i, b).partial(INDEX[tuple(sorted((a, b)))])
                      for b in ids if b != a and b != i)
        B[a, i] = exact_divide(twice, 2)
    assert not total(B[a, a] for a in ids)
    for i, j in edges:
        assert M[i, j] == total(B[k, i] * entry(Z, k, j) + B[k, j] * entry(Z, i, k)
                                for k in ids)

    # The projection below has one extra factor s, so the numerator
    # of the lifted bivector must be exactly divisible by s^3.
    projection = {b: s * y[b] - r[b] * y[pivot] for b in ids}
    lift = [total(B[a, b] * projection[b] for b in ids) if a in ids else Poly()
            for a in I]
    numerator = wedge(as_form(r), as_form(lift))
    return {p: cancel_variable(f, 10 + pivot, 3) for p, f in numerator.items()}


def check_lift(d, original=None):
    """Reconstruct T from the cubic alone by all five local formulas."""
    sections = [chart_section(d, pivot) for pivot in I]
    assert all(left == right for left, right in combinations(sections, 2))
    s = sections[0]
    assert s and all(sum(10 <= j < 15 for j in m) == 2 and
                     sum(15 <= j < 20 for j in m) == 1
                     for f in s.values() for m in f)
    r, y = variables(10), variables(15)
    assert not wedge(as_form(r), s)
    contracted = delta(s, start=10)
    A = [exact_divide(contracted.get((i,), Poly()), 5) for i in I]
    assert wedge(as_form(r), as_form(A)) == s

    def alternate(lift):
        diagonal = [substitute(f, dict(enumerate(r, 15))) for f in lift]
        quotients = [cancel_variable(f, 10 + i) for i, f in enumerate(diagonal)]
        assert all(g == quotients[0] for g in quotients)
        ly = substitute(quotients[0], dict(enumerate(y, 10)))
        return add(lift, times(-ly, r))

    recovered = alternate(A)
    tensor = [{(i, j): f.partial(10+i).partial(15+j) for i, j in EDGES}
              for f in recovered]
    assert tensor_value(tensor, r, y) == recovered
    assert not total(f.partial(15 + i) for i, f in enumerate(recovered))
    assert tensor_cubic(tensor) == d
    # A different representative forces a nonzero diagonal correction.
    change = total((i + 1) * y[i] for i in I)
    shifted = add(A, times(change, r))
    assert wedge(as_form(r), as_form(shifted)) == s
    assert alternate(shifted) == recovered
    if original is not None:
        assert tensor_value(original, r, y) == recovered
    source = "tensor basis" if original is not None else "cubic kernel basis"
    print("Lift from " + source + ": 5 charts, 10 overlaps, Euler recovery, alternation")


def check_divergence(tensor):
    """Alternate proof of the radial square step with all 45 parameters."""
    r, y = variables(10), variables(15)
    alpha = {p: variable(65 + i) for i, p in enumerate(EDGES)}
    a = pairing(r, y, alpha)
    assert pairing(y, r, alpha) == -a

    def divergence(vec):
        return total(f.partial(10 + i) for i, f in enumerate(vec))

    assert divergence(times(a, r)) == 6 * a
    A, B = tensor_matrix(tensor, r), tensor_matrix(tensor, y)
    trace = total(A[i][j] * B[j][i] for i, j in product(I, repeat=2))
    assert trace == total(B[i][j] * A[j][i] for i, j in product(I, repeat=2))
    square = tensor_value(tensor, r, tensor_value(tensor, r, y))
    assert divergence(square) == -trace
    print("Divergence: 6 alpha(r,y) and -tr(T_r T_y), full trace-free tensor space")


def check_pencils(tensor):
    """Check the pencil normalization and the 30 compatibility equations."""
    center = {(0, 1): ONE}
    volume = {(2, 3, 4): ONE}
    assert wedge(center, volume) == VOLUME
    r = [Poly(), Poly()] + variables(10, 3)
    t = variable(13)
    direction = contract(r, volume)
    assert wedge(center, direction) == contract(r, VOLUME)
    pencil = combine(center, scale(t, direction))
    assert not contract(r, pencil)
    assert wedge(pencil, pencil) == scale(2 * t, contract(r, VOLUME))
    # Rows on the 80 matrix entries of five quotient endomorphisms.
    traces = [{(i, j, j): 1 for j in I if i != j} for i in I]
    equations = [{(i, k, j): 1, (j, k, i): 1}
                 for i, j in EDGES for k in I if k != i and k != j]
    assert len(equations) == rank(equations) == 30
    assert rank(traces + equations) == 35
    values = {(i, k, j): entry(tensor[k], i, j)
              for i, j, k in product(I, repeat=3) if i != j and i != k}
    assert len(values) == 80 and rank(values.values()) == 45
    assert all(not total(c * values[p] for p, c in row.items())
               for row in traces + equations)
    print("Rank-two pencil: volume sign and linear term, 80 - 5 - 30 = 45")


def linear_maps():
    return [times(z, basis(i)) for i in I for z in Z.values()]


def vector_combination(vecs, coeffs):
    return [total(c * vecs[j][i] for j, c in coeffs.items()) for i in I]


def check_relaxations():
    """Test what is lost by weakening the exterior equations."""
    # A rank-two square-zero quotient operator fails the square condition.
    tensor = [{(2, 4): -ONE}, {(3, 4): -ONE}, {}, {}, {}]
    matrix = tensor_matrix(tensor, basis(4))
    assert rank(flatten(as_form(x)) for x in matrix) == 2
    assert all(not any(tensor_value(tensor, basis(4), v)) for v in matrix)
    d = tensor_cubic(tensor)
    assert not wedge(Z, d) and wedge(d, d)[0, 1, 2, 3].at(BASE) == -2

    # Even a simple cubic can fail to have three independent linear
    # sections. Solve the full section system for two forms beta.
    maps = linear_maps()
    for beta in ({(0, 1): ONE}, {(0, 1): ONE, (2, 3): ONE}):
        d = tensor_cubic([{}, {}, {}, {}, beta])
        assert any(d.values()) and not wedge(Z, d) and not wedge(d, d)
        assert not contract(basis(4), d)
        kernel = nullspace([flatten(contract(f, d)) for f in maps])
        sections = [vector_combination(maps, v) for v in kernel]
        assert len(sections) == 11 and all(not contract(f, d) for f in sections)
        assert all(not minors(*triple) for triple in combinations(sections, 3))

    # Expand D_T for general beta with v=e_1 and beta(v,-)=0.
    beta = {p: variable(10 + j) for j, p in enumerate(combinations(range(1, 5), 2))}
    d = tensor_cubic([beta, {}, {}, {}, {}])
    assert {p: f for p, f in d.items() if f} == wedge(contract(R, beta),
                                                      contract(basis(0), Z))
    assert not contract(basis(0), d) and not wedge(d, d)
    print("Weaker conditions: square coefficient -2, two simple cubics with 11 sections")


def check_derivatives():
    """Independent tests for linear sections obtained by differentiating R."""
    p, q = variables(10), variables(15)
    cone = wedge(as_form(p), as_form(q))
    repl = {INDEX[e]: f for e, f in cone.items()}

    def restriction(f):
        return total(p[i] * substitute(f[i], repl) for i in I)

    assert rank(restriction(f) for f in linear_maps()) == 40
    gradients = [[f.partial(k) for f in R] for k in range(10)]
    assert rank(flatten(as_form(vec)) for vec in gradients) == 10
    for edge, vec in zip(EDGES, gradients):
        single = {edge: ONE}
        assert not restriction(vec)
        assert contract(vec, VOLUME) == wedge(Z, single)
        assert not combine(contract(vec, Z), contract(R, single))
    brackets = [pairing(f, g) for f, g in combinations(gradients, 2)]
    assert rank(brackets) == 45
    print("Pfaffian derivatives: 10 independent maps, bracket rank 45")


def gradient(f):
    return [f.partial(10 + i) for i in I]


def check_candidates():
    """Reject two proposed triples and check a redundant, mixed family."""
    e = basis(0)
    g = add(times(Z[0, 1], basis(2)), times(-Z[0, 2], basis(1)))
    h = add(times(Z[0, 1], basis(4)), times(-Z[0, 4], basis(1)))
    assert not pairing(e, g) and not pairing(e, h)
    assert minors(e, g, h)[0, 2, 4].at(BASE) == 1
    missed = pairing(g, h)
    assert missed == Z[0, 1] * pfaffian4(Z, (0, 1, 2, 4))
    nearby = BASE.copy()
    nearby[INDEX[2, 4]] = 1
    assert missed.at(BASE) == 0 and missed.at(nearby) == 1

    # Linearize R at Z_* and homogenize its constant term using z_34.
    tangent = [total(f.partial(j).at(BASE) * variable(j) for j in range(10))
               - f.at(BASE) * Z[2, 3] for f in R]
    assert minors(e, g, tangent)[0, 2, 4].at(BASE) == 1
    residuals = [pairing(v, tangent) for v in (e, g)]
    assert residuals[0] == Z[0, 2] * Z[3, 4] - Z[0, 3] * Z[2, 4]
    for f in residuals:
        assert f and not f.at(BASE)
        assert all(not f.partial(j).at(BASE) for j in range(10))

    x = variables(10)
    u = 7 + x[0] + x[0] * x[0] + Z[3, 4] * x[0] + Z[1, 3] * Z[2, 4]
    v = x[2] * Z[0, 1] - x[1] * Z[0, 2] + 2 * u - 3 * x[0] + Z[1, 2] - 11
    family = list(Z.values()) + [u, v, x[0]]
    assert all(not pairing(gradient(a), gradient(b)) for a, b in combinations(family, 2))
    for extra in ([], [u * v, v * v]):
        rows = [{i: f.partial(i).at(BASE) for i in range(15)} for f in family + extra]
        assert rank(rows) == 12
    print("Candidates: missed Pfaffian, first-order agreement only, mixed family of rank 12")
    return (e, g), (gradient(u), gradient(v))


def check_extensions(pairs):
    """Supplementary finite tests in the full 70-dimensional gradient space.

    For each specified pair, the third gradient is unrestricted in this
    space. These tests do not establish the general nonexistence theorem.
    """
    x = variables(10)
    polynomials = x + [u * v for u, v in combinations_with_replacement(x, 2)]
    polynomials += [u * z for u in x for z in Z.values()]
    space = [gradient(f) for f in polynomials]
    assert len(space) == rank(flatten(as_form(f)) for f in space) == 70

    def centralizer(f, vecs):
        kernel = nullspace([pairing(f, v) for v in vecs])
        result = [vector_combination(vecs, row) for row in kernel]
        assert all(not pairing(f, h) for h in result)
        return result

    def test_pair(f, g, first_kernel):
        assert not pairing(f, g) and wedge(as_form(f), as_form(g))
        thirds = centralizer(g, first_kernel)
        assert len(thirds) >= 2
        for h in thirds:
            assert not pairing(f, h) and not minors(f, g, h)
        return len(thirds)

    for f, g in pairs:
        assert test_pair(f, g, centralizer(f, space)) == 13

    def triple(a, b, c):
        return add(times(Z[b, c], basis(a)),
                   add(times(-Z[a, c], basis(b)), times(Z[a, b], basis(c))))

    a = triple(0, 1, 2)
    starts = [basis(0), a, add(a, triple(0, 3, 4)), pairs[0][1],
              gradient(x[0] * x[1] + x[2] + x[0] * Z[3, 4]),
              gradient(total(u * u for u in x))]
    # Include first vectors with supports of increasing size. The step
    # 31 is coprime to 70, so the selected monomials are distinct.
    for size in (2, 3, 5, 9, 17, 35, 70):
        weights = {(31*j + size) % 70: (1, -2, -1, 2)[j % 4] for j in range(size)}
        starts.append(vector_combination(space, weights))
    # Test all basis directions and eight fixed signed combinations
    # of the centralizer of each prescribed first gradient.
    counts, dimensions = [], []
    for f in starts:
        seconds = centralizer(f, space)
        counts.append(len(seconds))
        mixtures = []
        for a, b in product(range(1, 5), (0, 1)):
            weights = {j: (a*j + b) % 7 - 3 for j in range(len(seconds))}
            mixtures.append(vector_combination(seconds, weights))
        for g in seconds + mixtures:
            if wedge(as_form(f), as_form(g)):
                dimensions.append(test_pair(f, g, seconds))
    assert counts[:6] == [18, 39, 13, 15, 2, 1]
    assert len(dimensions) >= 105 and min(dimensions) == 2 and max(dimensions) >= 13
    print("Extension tests over Q: 70 gradient parameters,",
          len(dimensions) + len(pairs), "pair cases, no independent third vector")


def pfaffian(form, ids):
    """Expand along the first row. The empty Pfaffian is one."""
    if not ids:
        return ONE
    return total(parity(j + 1) * form[ids[0], ids[j]] *
                 pfaffian(form, ids[1:j] + ids[j+1:])
                 for j in range(1, len(ids)))


def check_pencil_families():
    """Finite symbolic checks with all skew entries independent."""
    for n in (1, 3, 5, 7):
        ids = tuple(range(n))
        z = {pair: variable(i) for i, pair in enumerate(combinations(ids, 2))}
        t = len(z)

        def radical_on_prefix(form, length):
            return [parity(i) * pfaffian(form, ids[:i] + ids[i+1:length])
                    if i < length else Poly() for i in ids]

        for r in range(n // 2 + 1):
            s = n // 2 - r
            p = [2*s] + [2*s + 2*i - 1 for i in range(1, r+1)]
            q = [2*s + 2*i for i in range(1, r+1)]
            a = dict.fromkeys(zip(p[1:], q), ONE)
            pencil = combine(z, scale(variable(t), a))
            u = radical_on_prefix(pencil, n)
            assert not contract(u, pencil)
            assert all(m.count(t) <= r for f in u for m in f)
            flag = [radical_on_prefix(z, size) for size in range(1, 2*s+2, 2)]
            assert [coefficient(f, t, r) for f in u] == flag[-1]
            vectors = flag + [[coefficient(f, t, j) for f in u]
                              for j in reversed(range(r))]
            support = {(2*i, 2*i+1) for i in range(s)} | set(zip(p, q))
            point = [int(pair in support) for pair in z]
            assert len(vectors) == n // 2 + 1
            for degree, v in enumerate(vectors):
                assert {len(m) for f in v for m in f} == {degree}
            assert rank(dict(enumerate(f.at(point) for f in v))
                        for v in vectors) == len(vectors)
            for v, w in combinations(vectors, 2):
                assert not pairing(v, w, z) and not pairing(v, w, a)
    print("Odd pencils: 10 rank cases through size 7, degrees, both brackets, full rank")


def check_even_pencils():
    """Check leading terms at every nonzero rank, then regular cyclic families."""
    for n in (2, 4, 6, 8):
        ids = tuple(range(n))
        z = {pair: variable(i) for i, pair in enumerate(combinations(ids, 2))}
        pf = pfaffian(z, ids)
        c = {pair: -pf.partial(i) for i, pair in enumerate(z)}
        for i, j in product(ids, repeat=2):
            assert total(entry(z, i, h) * entry(c, h, j) for h in ids) == pf * int(i == j)
        t = len(z)
        for r in range(1, n // 2 + 1):
            frozen = {(i, i+1): ONE for i in range(0, 2*r, 2)}
            shifted = pfaffian(combine(z, scale(variable(t), frozen)), ids)
            assert max(m.count(t) for m in shifted) == r
            assert coefficient(shifted, t, r) == pfaffian(z, ids[2*r:])
            # The columns used in C(Z+tA) A omit an active index.
            for h, (i, j) in enumerate(z):
                if i < 2*r:
                    assert all(m.count(t) < r for m in shifted.partial(h))
        a = {(i, i+1): ONE for i in range(0, n, 2)}
        powers = [[ONE if i % 2 == 0 else Poly() for i in ids]]
        for _ in range(1, n // 2):
            image = [total(entry(z, i, j) * powers[-1][j] for j in ids) for i in ids]
            powers.append([-parity(i) * image[i ^ 1] for i in ids])
        for v, w in combinations(powers, 2):
            assert not pairing(v, w, z) and not pairing(v, w, a)
        point = [(1 + i // 2) * int((i, j) in a) for i, j in z]
        assert rank(dict(enumerate(f.at(point) for f in v))
                    for v in powers) == n // 2
    print("Even pencils: 10 leading terms, skew adjugates and cyclic families through size 8")


def check_central_quotient():
    """The relation z12 + z34 = 0, and the mixed Pfaffian in the proof."""
    free = [p for p in EDGES if p != (2, 3)]
    z = {p: variable(i) for i, p in enumerate(free)}
    z[2, 3] = -z[0, 1]
    x = [variable(9 + i) for i in I]
    r = radical(z)
    family = [z[p] for p in free] + [
        x[0], z[0, 2]*x[1] - z[0, 1]*x[2], total(x[i]*r[i] for i in I)]
    assert [max(map(len, f)) for f in family] == [1]*10 + [2, 3]
    jac = [[f.partial(i) for i in range(14)] for f in family]
    assert len(jac) == 12
    for u, v in combinations(jac, 2):
        assert not pairing(u[9:], v[9:], z)
    point = [int(p == (0, 1)) for p in free] + [0]*5
    rows = [dict(enumerate(f.at(point) for f in row)) for row in jac]
    assert all(rank(rows[:k]) == k for k in (10, 11, 12))
    assert minors(*(row[9:] for row in jac[-3:]))[0, 2, 4].at(point) == 1

    # In the complement with ordered basis p, q, a, c.
    zeta = {p: variable(i) for i, p in enumerate(combinations(range(4), 2))}
    qa = [zeta[1, 2], -zeta[0, 2], zeta[0, 1], Poly()]
    qc = [zeta[1, 3], -zeta[0, 3], Poly(), zeta[0, 1]]
    for i in (0, 1):
        assert not pairing(basis(i)[:4], qa, zeta)
        assert not pairing(basis(i)[:4], qc, zeta)
    mixed = pairing(qa, qc, zeta)
    assert mixed == zeta[0, 1] * pfaffian4(zeta, range(4))
    assert coefficient(coefficient(mixed, 1, 1), 4, 1) == -zeta[0, 1]
    corrected = [qc[0], qc[1], -variable(6), Poly()]
    assert not pairing(qa, corrected, zeta)
    print("Central quotient: 66 zero brackets, ranks 10, 11, 12, minor +1, mixed Pfaffian")


def main():
    if not __debug__:
        raise RuntimeError("Run without optimization to keep assertions enabled")
    check_radical_and_charts()
    check_family()
    check_central_quotient()
    check_pencil_families()
    check_even_pencils()
    check_reduction()
    check_action()
    check_delta()
    tensor, d = trace_free_tensor(*check_cubic_space())
    check_lift(cubic_from_chart())
    check_lift(d, tensor)
    check_pencils(tensor)
    check_square()
    check_divergence(tensor)
    check_image()
    check_split()
    check_relaxations()
    check_derivatives()
    check_moving_pair()
    check_extensions(check_candidates())
    check_exterior_diagnostic()
    print("PASS")


if __name__ == "__main__":
    main()
