"""Exact finite checks for the differential estimates and the two examples.

Python 3.8 or later.  All tests remain in force under -O.  Ranks of
truncated matrices are used only with the degree bounds or the quotient
descriptions in the paper.  A naive truncation of the whole complex would
create extra cycles at the cutoff.
"""

from fractions import Fraction
from itertools import accumulate, product
from math import comb, factorial, prod


def require(test, *context):
    if not test:
        raise ArithmeticError(*context)


def vandermonde(u):
    return prod(x - y for j, x in enumerate(u) for y in u[j + 1:])


def check_shifts(gaps):
    """Indices of the blocks and of the differential ranks start at one."""
    d = len(gaps)
    a = (0,) + tuple(accumulate(gaps))
    blocks = {j: range(-a[j], -a[j - 1]) for j in range(1, d + 1)}
    polar = [Fraction(1, prod(y - x for y in a if y != x)) for x in a]
    ranks = [0] + [3 * k * k + d + 2 for k in blocks] + [0]
    b = [x + y for x, y in zip(ranks, ranks[1:])]
    require(sum((-1)**j * x for j, x in enumerate(b)) == 0, "Euler", b)
    count = 0
    for i in blocks:
        denom = sum(polar[i:])
        require((-1)**i * denom > 0, "denominator sign", gaps, i)
        c = 1 / denom
        if len(set(gaps)) == 1:
            require(abs(c) / factorial(d) == Fraction(gaps[0]**d, comb(d - 1, i - 1)),
                    "uniform shifts", gaps, i)
        weights = 0
        sums = [0] * (d + 1)
        for u in product(*(block for j, block in blocks.items() if j != i)):
            # The empty product for d = 1 gives a single tuple of weight one.
            count += 1
            weight = vandermonde(u)
            require(weight > 0 and all(x > y for x, y in zip(u, u[1:])),
                    "root order", u)
            weights += weight
            for j, x in enumerate(a):
                # The root count decreases with t. Test t = 0 and -1.
                require(sum(v > -x for v in u) <= j, "upper layers", a, u, j)
                require(sum(v > -x - 1 for v in u) >= j - 1, "lower layers", a, u, j)
            for j, block in blocks.items():
                for t in block:
                    value = prod(t - v for v in u)
                    if j == i:
                        require((-1)**(i - 1) * value > 0, "omitted sign", t, u)
                    sums[j] += weight * value

        # Integrate the weighted polynomial on the lattice, then independently
        # recover its primitive's leading coefficient at the interpolation nodes.
        primitive = [Fraction(-d * z, weights) for z in accumulate(sums)]
        for j, total in enumerate(sums):
            require(Fraction(total, weights) == (-c / d if j == i else 0),
                    "block sum", a, i, j)
            require(primitive[j] == (c if j >= i else 0), "node", a, i, j)
        require(sum(x * y for x, y in zip(polar, primitive)) == 1, "monicity", gaps, i)
        tail = sum((-1)**(j - i) * b[j] for j in range(i, d + 1))
        require(tail == ranks[i], "alternating tail", i, b)
        loss = -sum((-1)**j * b[j] * sum(sums[:j + 1]) for j in blocks)
        require(Fraction(loss, weights * factorial(d - 1)) == abs(c) * tail / factorial(d),
                "telescoping", gaps, ranks, i)
    return count


def arithmetic():
    cases = {g for d in range(1, 6) for g in product((1, 2, 3), repeat=d)}
    cases.update((s,) * d for d in range(1, 10) for s in (1, 2))
    cases.update([(5,), (17,), (1, 7), (4, 2), (1, 5, 2), (3, 1, 2, 4),
                  (1, 1, 1, 1, 16), (12, 1, 1, 2, 1, 1), (3, 1, 5, 2, 1),
                  (1, 10, 1, 1, 1, 1, 1), (1,) * 10 + (3,)])
    count = sum(check_shifts(g) for g in sorted(cases))
    # The first occupied block can have nonzero sum without the weights.
    u = (-2, -1)
    unweighted = sum((t - x) * (t - y) for t, x, y in product(u, u, (-4, -3)))
    require(unweighted != 0, "unweighted control")
    # Two roots in the first block can violate concentration at j = 1.
    require(sum(v > -3 for v in (-1, -2)) > 1, "crowded block control")
    print("PASS:", len(cases), "shift lists,", sum(map(len, cases)),
          "omissions,", count, "root tuples and both averaging controls.")


def field_rank(vectors, p):
    """Dimension of the span, with p = 0 denoting the rational field."""
    pivots = {}
    for row in vectors:
        row = [x % p if p else Fraction(x) for x in row]
        for j in range(len(row)):
            if not row[j]:
                continue
            if j not in pivots:
                if p:
                    inv = pow(row[j], -1, p)
                    pivots[j] = [(x * inv) % p for x in row]
                else:
                    pivots[j] = [x / row[j] for x in row]
                break
            row = [x - row[j] * y for x, y in zip(row, pivots[j])]
            if p:
                row = [x % p for x in row]
    return len(pivots)


def monomials(max_degree, restricted=False):
    return [(i, n - i) for n in range(max_degree + 1)
            if not restricted or n != 1 for i in range(n + 1)]


def multiply(poly, monomial, target):
    """Coordinates in a total-degree truncation of the two-variable ring."""
    a, b = monomial
    return tuple(poly.get((i - a, j - b), 0) for i, j in target)


def equicharacteristic():
    r6 = monomials(6, True)
    r4 = monomials(4, True)
    r3 = monomials(3, True)
    s4 = monomials(4)
    one = (0, 0)
    f, g = {(2, 0): 1}, {(0, 2): 1}
    h, k = {(0, 2): -1, (1, 2): -1}, {(2, 0): 1, (3, 0): 1}
    unit = {one: 1, (1, 0): 1}
    for u, v in product(r6, repeat=2):
        z = tuple(x + y for x, y in zip(u, v))
        require(sum(z) > 6 or z in r6, "ring closure", z)
    for poly in (f, g, h, k):
        require(all(m in r6 and sum(m) >= 2 for m in poly), "minimality", poly)
    q = {(i + a, j + b) for (i, j), (a, b) in product(r6, [(2, 0), (0, 2)])
         if i + j + a + b <= 6}
    outside = set(r6) - q
    require(len(outside) == 6 and (2, 0) in q and (3, 0) in outside
            and all(sum(m) <= 3 for m in outside), "monomials modulo Q")

    # Columns of d1 and d2. The chain identity is checked over the integers.
    d1 = [multiply(poly, m, r6) for poly in (f, g) for m in r6]
    d2 = [multiply(h, m, r6) + multiply(k, m, r6) for m in r6]
    for v in d2:
        require(all(sum(x * y for x, y in zip(row, v)) == 0 for row in zip(*d1)),
                "composition")
    # d1 on degrees <= 4 and d2 on degrees <= 3 have untruncated outputs.
    first = [multiply(poly, m, r6) for poly in (f, g) for m in r4]
    cycles = [multiply({(0, 2): -1}, m, r4) + multiply(f, m, r4)
              for m in monomials(2)]
    image = [multiply(unit, m, s4) for m in r4]
    constant = multiply({one: 1}, one, s4)
    for p in (0, 2, 3, 5, 101):
        def rank(vectors):
            return field_rank(vectors, p)

        size = rank(d1)
        require(len(r6) - size == 6, "H0", p)
        require(rank(d1 + [multiply(k, one, r6)]) == size + 1, "entry ideal", p)
        require(rank(d2[:len(r3)]) == len(r3), "injective window", p)
        require(rank(cycles) == 2 * len(r4) - rank(first) == 6, "syzygies", p)
        for z in cycles:
            require(all(sum(x * y for x, y in zip(row, z)) == 0 for row in zip(*first)),
                    "syzygy equation", p)
        # (1+x)R contains the square of the ambient maximal ideal.
        require(len(s4) - rank(image) == 2, "H1", p)
        require(rank(image + [constant]) == rank(image) + 1, "nonboundary", p)
        if p:
            require(all((a, a) != (1, 0) for a in range(p)), "inverse in R", p)
            require(any((a, (a + b) % p) == (1, 0) for a, b in product(range(p), repeat=2)),
                    "inverse in S", p)
    print("PASS: Q, F_2, F_3, F_5, F_101. Homology dimensions (6, 2, 0) and entry ideals.")


def image_length(vectors, p, exponent):
    """Log base p of the span size over Z/(p**exponent).

    Pivot on a unit if there is one. Otherwise every vector is divisible
    by p and dividing by p identifies the image with one at lower precision.
    """
    if not vectors or not vectors[0] or exponent == 0:
        return 0
    modulus = p**exponent
    for i, row in enumerate(vectors):
        for j, a in enumerate(row):
            if a % p:
                inv = pow(a, -1, modulus)
                reduced = [
                    [(x - v[j] * inv * y) % modulus
                     for k, (x, y) in enumerate(zip(v, row)) if k != j]
                    for h, v in enumerate(vectors) if h != i
                ]
                return exponent + image_length(reduced, p, exponent)
    return image_length([[x // p for x in row] for row in vectors], p, exponent - 1)


def series_product(a, b, width):
    return tuple(sum(x * y for i, x in enumerate(a) for j, y in enumerate(b)
                     if i + j == n) for n in range(width))


def mixed_characteristic(p):
    """Use S/(p^4,x^4), with S = Z_p[[x]]. Both quotient kernels contain (p^4,x^4)S."""
    e = 4
    one, x, x2, x3 = [tuple(int(i == j) for j in range(4)) for i in range(4)]
    px = (0, p, 0, 0)
    unit = (1, 1, 0, 0)
    base = [one, px, x2, x3]
    f, g = (p**2, 0, 0, 0), x2
    h, k = (0, 0, -1, -1), (p**2, p**2, 0, 0)

    def mul(a, b):
        return series_product(a, b, 4)

    def multiples(gens):
        return [mul(a, b) for a, b in product(gens, base)]

    def length(vectors):
        return image_length(vectors, p, e)

    def member(v, vectors):
        return length(vectors + [v]) == length(vectors)

    for z in multiples(base):
        require(z[1] % p == 0 and member(z, base), "subring", p, z)
    ambient = 4 * e
    require(length(base) == ambient - 1 and not member(x, base), "S/R", p)
    short = multiples([(p, 0, 0, 0), x2, x3])
    maximal = short + multiples([px])
    require(not member(px, short) and length(maximal) == length(base) - 1,
            "maximal ideal needs px", p)
    require(all(member(mul(v, x), base) for v in maximal), "annihilator", p)
    for z in (f, g, h, k):
        require(member(z, maximal), "minimality", p, z)
    # Do not truncate the chain identity or the injectivity window.
    require(all(a + b == 0 for a, b in zip(series_product(f, h, 7),
                                          series_product(g, k, 7))), "chain", p)
    require(length([series_product(h, v, 7) for v in base]) == length(base),
            "injective window", p)
    q = multiples([f, g])
    require(all(z[1] % p**3 == 0 for z in q), "coefficient condition", p)
    require(k[1] % p**3 and not member(k, q), "entry ideal", p)
    require(length(base) - length(q) == 5, "H0 length", p)
    # The regular pair in S identifies cycles with S. Compute the quotient
    # by (1+x)R on the coefficient of the Koszul syzygy.
    boundaries = multiples([unit])
    require(ambient - length(boundaries) == 1, "H1 length", p)
    require(not member(one, boundaries) and member((p, 0, 0, 0), boundaries),
            "order of syzygy class", p)
    low = {tuple(c % p for c in z[:2]) for z in boundaries}
    require(low == {(0, 0), (1, 1)} and field_rank(low, p) == 1,
            "image modulo (p,x^2)", p)
    require((1, 0) not in {(c, c) for c in range(p)}, "inverse control", p)
    print("PASS: mixed (0, %d). Homology lengths (5, 1, 0), maximal and entry ideals." % p)


def main():
    arithmetic()
    equicharacteristic()
    for p in (2, 3, 5):
        mixed_characteristic(p)


if __name__ == "__main__":
    main()
