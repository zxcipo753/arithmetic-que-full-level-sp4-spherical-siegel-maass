#!/usr/bin/env python3
"""Exact finite checks for arithmetic QUE on congruence quotients of Sp4.

Run with Python 3.8 or later. Only the standard library is required.
These checks cover finite identities, not analytic estimates or convergence.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import gcd as gcd_pair, comb
from functools import reduce


def gcd(*values):
    return reduce(gcd_pair, values, 0)


def check(test, data):
    if not test:
        raise AssertionError(data)


def tr(a):
    return tuple(zip(*a))


def mul(a, b):
    cols = tr(b)
    return tuple(tuple(sum(x*y for x, y in zip(row, col))
                       for col in cols) for row in a)


def scale(a, c):
    return tuple(tuple(x*c for x in row) for row in a)


def add(a, b):
    return tuple(tuple(x+y for x, y in zip(r, s)) for r, s in zip(a, b))


def bracket(a, b):
    return add(mul(a, b), scale(mul(b, a), -1))


def diag(*v):
    return tuple(tuple(x if i == j else 0 for j in range(len(v)))
                 for i, x in enumerate(v))


def block(a, b, c, d):
    return tuple(x+y for x, y in zip(a+c, b+d))


I = diag(1, 1)
O = diag(0, 0)
J = block(O, I, scale(I, -1), O)
ID = diag(1, 1, 1, 1)
ZERO = scale(ID, 0)
pairs = list(combinations(range(4), 2))


def sharp(a):
    return mul(mul(scale(J, -1), tr(a)), J)


def row_form(a):
    """Row Hermite reduction. A complete key for a full-rank integral lattice."""
    m = list(map(list, a))
    for c in range(len(m)):
        for i in range(c+1, len(m)):
            while m[i][c]:
                q = m[c][c] // m[i][c]
                m[c], m[i] = m[i], [x-q*y for x, y in zip(m[c], m[i])]
        if m[c][c] < 0:
            m[c] = [-x for x in m[c]]
        check(m[c][c] > 0, a)
        for i in range(c):
            q = m[i][c] // m[c][c]
            m[i] = [x-q*y for x, y in zip(m[i], m[c])]
    return tuple(map(tuple, m))


def shape(a):
    """First two elementary divisors by gcd of entries and two-minors."""
    g = gcd(*(x for row in a for x in row))
    h = gcd(*(a[i][k]*a[j][l]-a[i][l]*a[j][k]
              for i, j in pairs for k, l in pairs))
    return g, h//g


def direct(p, n):
    """All HNF lattices of index p^(2n) tested by the alternating form alone."""
    m = p**n
    target = (1, p**(n-1))
    result = set()
    for exps in product(range(n+1), repeat=4):
        if sum(exps) != 2*n:
            continue
        a, b, c, d = (p**j for j in exps)
        # Inner products of the four triangular rows, reduced before looping.
        if b*d % m:
            continue
        for x, y, z, u, v, w in product(*(range(t) for t in (b, c, d, c, d, d))):
            if (a*u+x*v-b*z) % m or (a*c+x*w) % m or b*w % m or x*d % m:
                continue
            r = ((a, x, y, z), (0, b, u, v), (0, 0, c, w), (0, 0, 0, d))
            if shape(r) == target:
                result.add(r)
    return result


def adj2(m):
    (a, b), (c, d) = m
    return ((d, -b), (-c, a))


def plane_reps(p):
    return [diag(p, 1)] + [((1, b), (0, p)) for b in range(p)]


def sym(q):
    for u, v, w in product(range(q), repeat=3):
        yield ((u, v), (v, w))


def k_mat(a, m, d, x=0, y=0, z=0):
    # n((x,y),z) times the block Levi. Change to e1,e2,f1,f2 order.
    (u, v), (r, s) = m
    return ((a, x*r-y*u, z*d, x*s-y*v),
            (0, u, x*d, v), (0, 0, d, 0), (0, r, y*d, s))


def integral(a):
    out = tuple(tuple(int(v) for v in r) for r in a)
    check(a == out, a)
    return out


def make_list(p, kind):
    """Generate whole branch sums BEFORE coalescing left gamma cosets."""
    reps = plane_reps(p)
    first, second = {}, {}

    def insert(target, a):
        a = integral(a)
        key = row_form(a)
        check(key not in target, (kind, p, "duplicate", key))
        target[key] = a

    def combine(target, it, multiplicity):
        counts, mats = Counter(), {}
        for a in it:
            a = integral(a)
            key = row_form(a)
            counts[key] += 1
            mats[key] = a
        check(set(counts.values()) == {multiplicity}, (kind, p, Counter(counts.values())))
        for a in mats.values():
            insert(target, a)

    if kind == "K":
        for m in reps:
            insert(first, k_mat(p, m, 1))
        for m in reps:
            (u, v), (r, s) = m
            combine(first, (k_mat(1, m, p, Q(u*x+v*y, p), Q(r*x+s*y, p), Q(z, p))
                            for x, y, z in product(range(p), range(p), range(p*p))), p*p)
        insert(second, k_mat(p*p, scale(I, p), 1))
        for x, y, z in product(range(p), range(p), range(p*p)):
            insert(second, k_mat(1, scale(I, p), p*p, Q(x, p), Q(y, p), Q(z, p*p)))
        scalar = 0
        for l, m in product(reps, repeat=2):
            prod = mul(l, m)
            if shape2(prod) == p:
                scalar += 1
                continue
            (u, v), (r, s) = prod
            combine(second, (k_mat(p, prod, p, Q(u*x+v*y, p), Q(r*x+s*y, p), z)
                             for x, y, z in product(range(p), range(p), range(p*p))), p**3)
        check(scalar == p+1, scalar)
        for u in range(1, p):
            insert(second, k_mat(p, scale(I, p), p, z=Q(u, p)))
    else:
        insert(first, block(scale(I, p), O, O, I))
        for x in sym(p):
            insert(first, block(I, x, O, scale(I, p)))
            if x != O and (x[0][0]*x[1][1]-x[0][1]**2) % p == 0:
                insert(second, block(scale(I, p), x, O, scale(I, p)))
        for m in reps:
            b = tr(adj2(m))
            combine(first, (block(m, mul(m, x), O, b) for x in sym(p)), p*p)
            insert(second, block(scale(m, p), O, O, b))
            combine(second, (block(m, mul(m, x), O, scale(b, p)) for x in sym(p*p)), p**3)
    for n, target in enumerate((first, second), 1):
        check(len(target) == (1+p)*(1+p*p)*p**(n-1), (p, kind, len(target)))
        for a in target.values():
            check(mul(a, sharp(a)) == scale(ID, p**n), (p, kind, a))
            check(shape(a) == (1, p**(n-1)), (p, kind, a))
            check(row_form(sharp(a)) in target, (p, "inverse", a))
    return first, second


def shape2(m):
    return gcd(*(x for r in m for x in r))


def check_paths():
    tables = {}
    for p in (2, 3, 5):
        t, z = make_list(p, "S")
        t2, z2 = make_list(p, "K")
        check(t.keys() == t2.keys() and z.keys() == z2.keys(), (p, "two marks"))
        if p <= 3:
            for n, table in enumerate((t, z), 1):
                hnf = direct(p, n)
                check(hnf == set(table), (p, n, len(hnf), len(table)))
        tables[p] = t, z
        d = (p+1)*(p*p+1)
        paths = Counter(row_form(mul(a, b)) for a, b in product(t.values(), repeat=2))
        check(paths.pop(scale(ID, p)) == d, p)
        check(all(paths.pop(h) == p+1 for h in z), p)
        check(len(paths) == d*p**3 and set(paths.values()) == {1}, p)
        check(all(shape(h) == (1, 1) for h in paths), p)
        if p <= 3:
            square = Counter(row_form(mul(a, b)) for a, b in product(z.values(), repeat=2))
            check(square.pop(scale(ID, p*p)) == p*d, p)
            check(all(square.pop(scale(h, p)) == p-1 for h in z), p)
            check(all(square.pop(scale(h, p)) == p+1 for h in paths), p)
            check(set(square.values()) == {1} and all(shape(h) == (1, p*p)
                                                       for h in square), p)
        # All simple steps from representatives of dominant Cartan types.
        for n in range(9):
            for a, b in product(range(n+1), repeat=2):   # doubled parameters
                if a < b or (a-n) % 2 or (b-n) % 2:
                    continue
                start = diag(*(p**((n+j)//2) for j in (a, b, -a, -b)))
                actual = Counter(shape(mul(r, start)) for r in t.values())
                predicted = Counter()
                for r, s in product((-1, 1), repeat=2):
                    u, v = sorted((abs(a+r), abs(b+s)), reverse=True)
                    predicted[p**((n+1-u)//2), p**((n+1-v)//2)] += p**(2*(r>0)+(s>0))
                check(predicted == actual, (p, a, b, actual, predicted))
        print("PASS cosets, adjoints, path multiplicities and Cartan steps", p, len(t), len(z))
    for i, j in product((0, 1), repeat=2):
        a, b = tables[2][i].values(), tables[3][j].values()
        left = {row_form(mul(x, y)) for x in a for y in b}
        check(len(left) == len(a)*len(b) and left == {row_form(mul(y, x)) for x in a for y in b},
              (i, j, "primary decomposition"))
    return tables


def check_spectral_corner():
    # t=s=0 makes the spin polynomial 1+X^4. Recover the exact W4 value
    # from the normalized reverse transitions and the independent Z square.
    def shifts(pair):
        a, b = pair
        for r, s in product((-1, 1), repeat=2):
            yield tuple(sorted((abs(a+r), abs(b+s)), reverse=True)), 2*(r > 0)+(s > 0)

    tests = 0
    for p in (3, 5, 7, 11, 19, 101, 1009):
        def coefficients(src):
            # doubled coweights, q normalizes each edge
            c, d = src
            expansion = {}
            for dst, _ in shifts(src):
                a, b = dst
                power = 2*a+b-3-2*c-d
                check(power % 2 == 0, (src, dst))
                expansion[dst] = sum(Q(p)**(k+power//2) for dest, k in shifts(dst) if dest == src)
            return expansion

        degree = (1+p)*(1+p*p)
        eigen = {(0, 0): Q(1), (1, 1): Q(0), (2, 0): -1-Q(1, p*p)}

        def solve(src, dst):
            coeff = coefficients(src)
            leader = coeff.pop(dst)
            check(leader == 1, (p, src, leader))
            eigen[dst] = (eigen[1, 1]*eigen[src]-sum(c*eigen[a] for a, c in coeff.items()))/leader

        solve((1, 1), (2, 2))
        solve((2, 0), (3, 1))
        solve((2, 2), (3, 3))
        z = eigen[2, 0]
        eigen[4, 0] = z*z-Q(p+1, p)*eigen[2, 2]-Q(p-1, p*p)*z-Q(degree, p**3)
        solve((3, 1), (4, 2))
        solve((3, 3), (4, 4))
        check(eigen[2, 2] == 0 and abs(eigen[4, 4]) >= Q(1, 2), (p, eigen))
        tests += 1
    print("PASS balanced fourth step when the first two values vanish", tests)


def check_radical():
    # Products of finite Heisenberg translations in the twisted group ring.
    # At every nontrivial central character the square of sum W(v) equals p^2 I.
    # Working with integral phase counts detects equality modulo 1+X+...+X^(p-1).
    count = 0
    for p in (3, 5, 7, 11):
        points = list(product(range(p), repeat=2))
        lines = [(1, j) for j in range(p)] + [(0, 1)]
        for x, y in points:
            pol = Counter((a*y-b*x) % p for a, b in points)
            if (x, y) == (0, 0):
                check(pol == {0: p*p}, p)
            else:
                check(len(pol) == p and set(pol.values()) == {p}, (p, x, y))
                check(sum((a*x+b*y) % p == 0 for a, b in lines) == 1, p)
        for a, b, c in product(range(p), repeat=3):
            if a == b == c == 0:
                continue
            kernels, zeros = 0, 0
            for x, y in lines:
                u, v = (a*x+b*y) % p, (b*x+c*y) % p
                kernels += (u == v == 0)
                zeros += (x*u+y*v) % p == 0
            check(kernels <= 1 and zeros <= 2, (p, a, b, c))
            count += 1
    print("PASS finite center phases, horizontal and quadratic projections", count)


def poly_mul(a, b):
    c = [0]*(len(a)+len(b)-1)
    for i, r in enumerate(a):
        for j, s in enumerate(b):
            c[i+j] += r*s
    return c


def check_elimination():
    count = 0
    for t, s in product(range(-9, 10), repeat=2):
        # Eliminate the Levi variable by coefficient convolution.
        k = poly_mul([1, 2, 1], [1, -s, 1])
        k[2] += t*t
        h = poly_mul([1, 0, 1], [1, -t, 1])
        h[2] += s-2
        check(k == [1, 2-s, 2-2*s+t*t, 2-s, 1] and h == [1, -t, s, -t, 1],
              (t, s, h, k))
        count += 1
    for x, y in product((Q(1), Q(-1), Q(3, 2), Q(-4, 3), Q(7, 2)), repeat=2):
        spin = (x, 1/x, y, 1/y)
        t = sum(spin)
        s = sum(i*j for i, j in combinations(spin, 2))
        standard = (x*y, x/y, y/x, 1/(x*y))
        for roots, target in ((spin, [1, -t, s, -t, 1]),
                              (standard, [1, 2-s, 2-2*s+t*t, 2-s, 1])):
            poly = [1]
            for r in roots:
                poly = poly_mul(poly, [1, -r])
            check(poly == target, (x, y, target))
    # Trivial spherical values using p = q^2, so half-powers are exact.
    for q in (2, 3, 5, 7):
        p = q*q
        t = Q((p+1)*(p*p+1), q**3)
        z = Q((p+1)*(p*p+1), p)
        s = z+1+Q(1, p*p)
        for val, coeff in ((q**3, [1, -t, s, -t, 1]),
                           (p*p, [1, 2-s, 2-2*s+t*t, 2-s, 1])):
            check(sum(c*val**j for j, c in enumerate(coeff)) == 0, (p, coeff))
    print("PASS two reciprocal polynomials and independent root products", count)


def check_shift_direction():
    # Model a primitive Fourier digit by (valuation, log_p gap). The evaluation
    # U f(u,D)=normalization * f(p u,p D) moves a mode from height h to h-1
    # with valuation increased by one, in a normalized orthogonal basis.
    def u(key):
        level, height = key
        return level+1, height-1

    def b(key):
        level, height = key
        return (level-1, height+1) if level else None

    def power(f, key, n):
        for _ in range(n):
            key = f(key)
            if key is None:
                break
        return key

    tests = 0
    for j, i, level, height in product(range(9), range(9), range(11), range(-9, 10)):
        if level < j:
            continue
        out = power(b, (level, height), j)
        source = power(u, out, i)
        check(power(b, source, i) == out, (j, i, source))
        check(source == (level+i-j, height+j-i), (j, i, level, height))
        for thresh in (-4, 0, 3):
            check((height > thresh) == (out[1] > thresh+j) ==
                  (source[1] > thresh+j-i), (source, out))
        # Section 5 uses w_{p,i}=|c_i|^2 p^{+\sigma i}.
        # Here t models p^sigma and |c_i| = i+1.
        t = Q(9, 8)
        wi, wj = Q((i+1)**2, 1)*t**i, Q((j+1)**2, 1)*t**j
        ratio = Q((i+1)**2, (j+1)**2)
        tangent = t**(i-j)
        check(ratio == (wi/wj)*t**(j-i), (i, j, "coefficient ratio"))
        check(wi/wj == ratio*tangent, (i, j))
        check((ratio/(wi/wj))*tangent == 1, (i, j, "positive shift"))
        if i != j:
            opposite_ratio = ratio*t**(j-i)
            residual = (ratio/opposite_ratio)*tangent
            check(residual == t**(2*(i-j)) and residual != 1,
                  (i, j, "opposite exponent should fail"))
        tests += 1
    print("PASS adjoint input/output heights and power cancellation", tests)


def check_tail():
    count = 0
    # Test entire output rows, including reversals into already occupied levels.
    n = 3
    for weights in ((1, 2, 3, 2, 1, 1, 2, 3, 3), (1, 3, 1, 1, 2, 1, 3, 1, 2), (1,)*9):
        loads = Counter()
        for e in product(range(10), repeat=n):
            b = [sum(x >= i for x in e) for i in range(9)]
            j = max(range(9), key=lambda i: weights[i]*b[i])
            for p, x in enumerate(e):
                if x < j:
                    continue
                for i in range(9):
                    if i == j:
                        continue
                    out = e[:p]+(x+i-j,)+e[p+1:]
                    inverse = sum(v >= i for v in out)
                    check(inverse <= b[i]+1 and weights[i]*inverse <= 2*weights[j]*b[j],
                          (e, j, i, out))
                    loads[i, j, out] += Q(weights[i], weights[j]*b[j])
                    count += 1
        check(max(loads.values()) <= 2, "preimage budget")
    delta = Q(1, 100)
    check(16*delta < 1 and Q(8, 40) < Q(1, 4), "bounds at maximum")
    # kappa = 1/(3*81^2), b = 1000000. Use exp(x) >= x^5/5!.
    x = Q(1000000, 3*81**2)
    check(x**5 > 120*72*32*2, "logarithmic saving")
    print("PASS weighted threshold shifts and output budgets", count)


def stable_count(rows, d, n):
    return sum(all(v % n == 0 for row in mul(mul(r, d), sharp(r)) for v in row)
               for r in rows)


def check_splitting(tables):
    total = 0
    split = diag(1, -1, 1, -1)
    skew = diag(1, 1, -1, -1)
    for p, (first, _) in tables.items():
        if p == 2:
            continue
        d = len(first)
        nonsquare = next(i for i in range(1, p) if i not in {j*j % p for j in range(p)})
        m = ((0, nonsquare), (1, 0))
        other = block(m, O, O, tr(m))
        for tensor, expected in ((split, (p+1)**2), (other, p*p+1), (skew, p+3)):
            check(stable_count(first.values(), tensor, p) == expected,
                  (p, tensor, expected))
            if tensor == skew:
                continue
            check(sharp(tensor) == tensor, tensor)
            samples = 0
            for a in first.values():
                b = mul(mul(a, tensor), sharp(a))
                if all(v % p == 0 for row in b for v in row):
                    continue
                check(all(v % p == 0 for row in mul(b, b) for v in row), b)
                ret = Counter()
                for c in first.values():
                    f = mul(mul(c, b), sharp(c))
                    g = gcd(p*p, *(v for r in f for v in r))
                    ret[g] += 1
                check(ret[p*p] == 1 and ret[p]+1 <= 1+p*(p+1) and sum(ret.values()) == d,
                      (p, b, ret))
                samples += 1
                total += 1
                if p >= 5 and samples == 12:
                    break
    # A stable skew tensor with zero eigenplane and one with nonreal eigenpair.
    for p in (3, 5):
        t = tables[p][0]
        for tensor in (J, diag(1, 0, -1, 0), skew):
            check(sharp(tensor) == scale(tensor, -1), tensor)
            check(stable_count(t.values(), tensor, p) <= 4*p, (p, tensor))
    print("PASS rational split and nonsplit tensors, unique lower neighbors", total)


def check_quartics(tables):
    # D^2 has 2 by 2 blocks C with polynomial X^2 - 6X + 7.
    # The roots 3 +/- sqrt(2) have nonsquare norm 7, so both signs yield
    # irreducible quartics. Count stable free planes over Z/3 and Z/9 directly.
    c = ((2, 1), (1, 4))
    total = 0
    for sign in (1, -1):
        d = block(O, I, scale(c, sign), O)
        square = mul(d, d)
        check(sharp(d) == scale(d, -1) and
              mul(square, square) == add(scale(square, 6*sign), scale(ID, -7)), d)
        for p in (3, 5):
            reps = tuple(tables[p][0].values())
            count = stable_count(reps, d, p)
            check(count <= 4, (p, sign, count))
            total += len(reps)
            if p == 3:
                free = [mul(a, b) for a in reps for b in reps if shape(mul(a, b)) == (1, 1)]
                check(stable_count(free, d, p*p) == count, (sign, count))
                total += len(free)
    print("PASS simple quartic, totally real and CM stable-lattice tests", total)


def unit(i, j):
    return tuple(tuple(int((s, t) == (i, j)) for t in range(4)) for s in range(4))


def check_walls():
    roots = {(2, 0): unit(0, 2), (0, 2): unit(1, 3),
             (1, 1): add(unit(0, 3), unit(1, 2)),
             (1, -1): add(unit(0, 1), scale(unit(3, 2), -1))}
    roots.update({(-i, -j): tr(x) for (i, j), x in tuple(roots.items())})
    for (a, x), (b, y) in product(roots.items(), repeat=2):
        c = (a[0]+b[0], a[1]+b[1])
        check(sharp(x) == scale(x, -1), x)
        if c in roots:
            check(bracket(x, y) in [scale(roots[c], k) for k in (-2, -1, 1, 2)], (a, b))
    axes = ((1, 0), (0, 1), (1, 1), (1, -1))
    cases = []
    for mask in product((0, 1), repeat=8):
        r = {x for x, keep in zip(roots, mask) if keep}
        if not all(any(sign*(a*i+b*j) > 0 for i, j in r)
                   for (a, b), sign in product(axes, (-1, 1))):
            continue
        if all((i+k, j+l) in r or (i+k, j+l) not in roots
               for (i, j), (k, l) in product(r, repeat=2)):
            cases.append(r)
    check(len(cases) == 2 and {len(r) for r in cases} == {4, 8}
          and {x for x in roots if 0 in x} in cases, cases)
    for x, y in product(range(11), repeat=2):
        if not x:
            continue
        h = diag(x, y, -x, -y)
        h3 = mul(h, mul(h, h))
        regular = (x*h3[1][1]-y*h3[0][0] != 0)
        check(regular == (x != y and y != 0), h)
        for (a, b), z in roots.items():
            check(bracket(h, z) == scale(z, a*x+b*y), (x, y, a, b))
    print("PASS symplectic brackets, wall ranks and all 256 root subsets")


def check_singular():
    # Symmetric directions on the Siegel wall, including singular products.
    count = 0
    def determinant(x):
        return x[0][0]*x[1][1]-x[0][1]*x[1][0]

    for b, c in product(sym(4), repeat=2):
        if b == O or c == O:
            continue
        bc = mul(b, c)
        d = determinant(bc)
        trace = bc[0][0]+bc[1][1]
        up, low = block(O, b, O, O), block(O, O, c, O)
        h = bracket(up, low)
        check(h == block(bc, O, O, scale(tr(bc), -1)), (b, c))
        check(bracket(h, up) == block(O, scale(mul(bc, b), 2), O, O), (b, c))
        if d:
            # C (trace(BC)I-BC) = det(BC) B^{-1}.
            test = add(scale(c, trace), scale(mul(c, bc), -1))
            check(mul(b, test) == scale(I, d), (b, c, d))
        elif trace == 0 and determinant(b):
            new = mul(bc, b)
            check(new != O and determinant(new) == 0 and mul(new, c) == O, (b, c))
        count += 1
    # Cross directions on the Klingen wall. e1 and f1 have indices 0,2.
    def cross(i, j):
        return mul(add(unit(i, j), unit(j, i)), J)
    for v, w in product((1, 3), repeat=2):
        h = bracket(cross(0, v), cross(2, w))
        if v == w:
            check(h == cross(v, v) or h == scale(cross(v, v), -1), (v, w, h))
        else:
            check(h[1][1] == -h[3][3] != 0 and h[0][0] == -h[2][2] != 0, h)
    print("PASS singular symmetric blocks and paired cross directions", count)


def check_shears():
    def inv(a):
        return scale(adj2(a), Q(1, a[0][0]*a[1][1]-a[1][0]*a[0][1]))

    def upper(x):
        return block(I, x, O, I)

    def lower(y):
        return block(I, O, y, I)

    def levi(l):
        return block(l, O, O, tr(inv(l)))

    count = 0
    for y, x in product(sym(3), (diag(1, 2), diag(2, 0), diag(0, 3))):
        l = ((2, 1), (1, 1))
        den = add(I, mul(y, x))
        if den[0][0]*den[1][1] == den[0][1]*den[1][0]:
            continue
        t = inv(den)
        a = mul(mul(l, mul(x, t)), tr(l))
        b = mul(l, tr(t))
        c = mul(t, y)
        check(mul(levi(l), mul(lower(y), upper(x))) ==
              mul(upper(a), mul(levi(b), lower(c))), (x, y))
        count += 1
    # Compare the scaled, off-diagonal shear with its limit using rational error.
    for l, m, w, a, b in product((-1, 0, 1), repeat=5):
        r = 10000
        h = ((1, Q(l, r)), (Q(m, r), 1))
        y = ((Q(a, r), Q(w, r*r)), (Q(w, r*r), Q(b, r)))
        x = diag(Q(r, 5), Q(r, 7))
        t = inv(add(I, mul(y, x)))
        actual = mul(mul(h, mul(x, t)), tr(h))[0][1]
        u, v = Q(1, 5+a), Q(1, 7+b)
        check(abs(actual-(m*u+l*v-w*u*v)) < Q(1, r), (l, m, w, a, b))
        count += 1
    for r in (Q(2), Q(3, 4)):
        for e in (Q(1, 10), Q(-1, 20)):
            up = lambda a: ((1, a), (0, 1))
            v = mul(mul(up((r-1)/e), tr(up(e))), up((1/r-1)/e))
            check(v == ((r, 0), (e, 1/r)), (r, e))
    print("PASS Levi shearing, rescaled mixed entry and unipotent products", count)


def level_transition(a, p, power, k, d):
    # d is p^k times a self-adjoint mark (primitive at p if k>0).
    b = mul(mul(a, d), sharp(a))
    e = k + power
    while e > 0 and all(v % p == 0 for row in b for v in row):
        e -= 1
        b = tuple(tuple(v//p for v in row) for row in b)
    return e, b


def check_even_shell(tables):
    # Composition uses the raw reps, with no change of section between steps.
    # Count both sides of A_{k+1} B_k = Z_{k+1,k} at each tested upper vertex.
    trials = 0
    for p in (3, 5):
        t, z = (tuple(d.values()) for d in tables[p])
        # The (2,0) block in the proof uses commutation, including all paths.
        if p == 3:
            tz = Counter(row_form(mul(b, a)) for a in t for b in z)
            zt = Counter(row_form(mul(a, b)) for a in t for b in z)
            check(tz == zt, "T Z versus Z T")
        a = ((0, 2), (1, 0))   # 2 is a nonsquare at both primes
        for d0 in (diag(1, -1, 1, -1), block(a, O, O, tr(a))):
            split = d0[0][0] == 1
            n = (p+1)**2 if split else p*p+1
            stable, up = [], []
            for r in t:
                j, dd = level_transition(r, p, 1, 0, d0)
                (stable if j == 0 else up).append((r, dd))
            check(len(stable) == n and len(up) == len(t)-n, (p, n))
            check(Q(len(up), p**3) == 1+Q(-1 if split else 1, p**2), "beta")
            if p == 3:
                # Raw paths from level zero through a level-one vertex and
                # back by a Z edge. Remove the common scalar p at the end.
                returns = Counter()
                for r, d in up:
                    for s in z:
                        if level_transition(s, p, 2, 1, d)[0] == 0:
                            returns[row_form(integral(scale(mul(s, r), Q(1, p))))] += 1
                check(returns == {row_form(a): p*(p-1 if split else p+1)
                                  for a, _ in stable}, ("B0* Z10", p, split))
            # Each stable target has the same number of incidences
            # with unstable planes in the residue quadrangle.
            for s, _ in stable:
                count = sum(shape(mul(r, sharp(s))) == (1, p) for r, _ in up)
                check(count == (p-1 if split else p+1)*p, (p, count, split))
            frontier = [d for _, d in up]
            for k in (1, 2, 3):
                # All first shells at 3, then fixed subsamples.
                if k > 1 or p == 5:
                    frontier = frontier[::max(1, len(frontier)//5)][:5]
                future = []
                for d in frontier:
                    tt = [(r, *level_transition(r, p, 1, k, d)) for r in t]
                    check(Counter(j for _, j, _ in tt) ==
                          {k-1: 1, k: p*(p+1), k+1: p**3}, (p, k, "T-degrees"))
                    future.extend(dd for _, j, dd in tt if j == k+1)
                    zz = [(r, level_transition(r, p, 2, k, d)[0]) for r in z]
                    check(all(abs(k-j) <= 1 for _, j in zz) and
                          sum(j == k for _, j in zz) <= p*(p+1), (p, k, "Z-degrees"))
                    target = {row_form(r): p for r, j in zz if j == k-1}
                    check(len(target) == p+1, (p, k, len(target)))
                    paths = Counter()
                    for r, j, dd in tt:
                        if j != k:
                            continue
                        for s in t:
                            if level_transition(s, p, 1, k, dd)[0] == k-1:
                                paths[row_form(mul(s, r))] += 1
                    check(paths == target, (p, k, "horizontal followed by down", paths, target))
                    trials += 1
                frontier = future
    print("PASS even shell identities, exact signed-square replacement", trials)


def mod(a, n):
    return tuple(tuple(x % n for x in row) for row in a)


def invmodmat(a, multiplier, n):
    b = mod(scale(sharp(a), pow(multiplier, -1, n)), n)
    check(mod(mul(a, b), n) == mod(ID, n), ("local inverse", n))
    return b


def check_level_labels(tables):
    # An extra two-state register for each residue unit. Traversing twice
    # gives the scalar row action. This avoids fractional complex phases.
    count = 0
    for n in (2, 4, 6, 7, 8, 9, 10, 12, 25, 35):
        units = tuple(i for i in range(n) if gcd(i, n) == 1)
        samples = [ID, J, block(I, ((1, 1), (1, 0)), O, I)]
        for v in ((1, 0, 1, 2), (2, -1, 3, 1)):
            w = (v,)
            samples.append(add(ID, mul(mul(tr(w), w), J)))
        for a in samples:
            check(mul(a, sharp(a)) == ID, a)
        for p in (2, 3, 5):
            # When p divides the modulus, no inverse exists on the full
            # congruence module and the choice of translations degenerates.
            bad = n % p == 0
            check(len({n*i % p for i in range(p)}) == (1 if bad else p), (n, p))
            for power, group in enumerate(tables[p], 1):
                for a in group.values():
                    if bad:
                        check(mul(a, sharp(a)) == scale(ID, p**power)
                              and mod(sharp(a), p) != ZERO, ("singular bad branch", p))
                        continue
                    aa = mod(a, n)
                    ai = invmodmat(aa, p**power, n)
                    r = samples[count % len(samples)]
                    mark = diag(p**power, p**power, 1, 1)
                    h = mod(mul(mul(mark, r), ai), n)
                    check(mod(mul(h, sharp(h)), n) == ID and
                          mod(mul(h, aa), n) == mod(mul(mark, r), n), (p, n, "marking"))
                    if power == 2:
                        # Mark p I is the normalized determinant-one rule.
                        corr = mod(scale(mul(r, ai), p), n)
                        check(mod(mul(corr, sharp(corr)), n) == ID, corr)
                        check(corr == mod(mul(r, sharp(mod(scale(aa, pow(p, -1, n)), n))), n),
                              (p, n, "scalar marking"))
                    count += 1

        def half(label, unit, sign):
            r, bits = label
            i = units.index(unit % n)
            digit = (bits >> i) & 1
            if digit == int(sign > 0):
                r = mod(scale(r, pow(unit, -sign, n)), n)
            return r, bits ^ (1 << i)

        def act(label, a, factors):
            m = 1
            for u in factors:
                m *= u
            r, bits = label
            label = mod(mul(r, invmodmat(a, m, n)), n), bits
            for u in factors:
                label = half(label, u, -1)
            return label

        for p, q in product(units, repeat=2):
            a, b = mul(diag(p, p, 1, 1), J), mul(samples[2], diag(q, q, 1, 1))
            for bits in (0, (1 << len(units))-1, 5 % (1 << len(units))):
                start = mod(samples[4], n), bits
                check(half(half(start, p, 1), p, 1) ==
                      (mod(scale(start[0], pow(p, -1, n)), n), bits), (n, p, bits))
                check(act(start, scale(ID, p), (p, p)) == start, (n, p, "scalar"))
                check(act(act(start, a, (p,)), sharp(a), (p,)) == start, (n, p, "adjoint"))
                check(act(act(start, a, (p,)), b, (q,)) == act(start, mul(b, a), (q, p)),
                      (n, p, q, "composition"))
                check(act(start, scale(a, q), (q, q, p)) == act(start, a, (p,)), "scaling")
                check(half(half(start, p, 1), q, 1) == half(half(start, q, 1), p, 1), "bits")
    print("PASS level permutations, central correction and excluded bad matrices", count)


class Poly:
    """Sparse exact Laurent polynomials in three independent indeterminates."""
    def __init__(self, v):
        if isinstance(v, Poly):
            self.d = v.d
        elif isinstance(v, dict):
            self.d = {a: x for a, x in v.items() if x}
        else:
            self.d = {(0, 0, 0): v} if v else {}

    def __add__(self, rhs):
        d = Counter(self.d)
        d.update(Poly(rhs).d)
        return Poly(dict(d))

    __radd__ = __add__

    def __neg__(self):
        return Poly({a: -b for a, b in self.d.items()})

    def __sub__(self, rhs):
        return self + -Poly(rhs)

    def __rsub__(self, lhs):
        return -self + lhs

    def __mul__(self, rhs):
        d = Counter()
        for a, b in self.d.items():
            for c, e in Poly(rhs).d.items():
                d[tuple(i+j for i, j in zip(a, c))] += b*e
        return Poly(dict(d))

    __rmul__ = __mul__

    def __pow__(self, n):
        if n < 0:
            check(len(self.d) == 1, "negative powers require a monomial")
            a, v = next(iter(self.d.items()))
            check(v == 1, "unit monomial required")
            return Poly({tuple(n*i for i in a): 1})
        r = Poly(1)
        for _ in range(n):
            r = r*self
        return r

    def __eq__(self, rhs):
        return self.d == Poly(rhs).d

    def at(self, x, y, z):
        return sum(v*x**i*y**j*z**k for (i, j, k), v in self.d.items())


def check_symbolic():
    t, s, q = (Poly({tuple(int(i == j) for i in range(3)): 1}) for j in range(3))
    x, y = t, s
    spin = [x, x**-1, y, y**-1]
    a = sum(spin)
    b = sum(r*u for r, u in combinations(spin, 2))

    def rp(factors):
        v = [1]
        for f in factors:
            v = poly_mul(v, [1, -f])
        return v
    check(rp(spin) == [1, -a, b, -a, 1], "spin")
    check(rp([x*y, x*y**-1, x**-1*y, (x*y)**-1]) ==
          [1, 2-b, 2-2*b+a*a, 2-b, 1], "four noncentral standard weights")
    even = poly_mul([1, -t, s, -t, 1], [1, t, s, t, 1])
    check(even == [1, 0, 2*s-t*t, 0, s*s+2-2*t*t, 0, 2*s-t*t, 0, 1], "even shift")
    check(rp([i**2 for i in spin]) == [1, 2*b-a*a, 2+b*b-2*a*a, 2*b-a*a, 1], "squared")
    z = s-1-q*q
    e = {(0, 0): Poly(1), (1, 1): t, (2, 0): z}
    # Coordinates are doubled. Multiplying by T gives a coefficient q^j
    # for each reverse cell, with j the dominance correction.
    def shifts(pair):
        a, b = pair
        for r, u in product((-1, 1), repeat=2):
            c = tuple(sorted((abs(a+r), abs(b+u)), reverse=True))
            yield c, 2*(r > 0)+(u > 0)
    def step(src):
        a, b = src
        d = {}
        for dst, _ in shifts(src):
            c, f = dst
            coef = Poly(0)
            for v, k in shifts(dst):
                if v == src:
                    w = 2*a+b+3-2*c-f-2*k
                    check(w >= 0 and w % 2 == 0, (w, dst))
                    coef += q**(w//2)
            check(coef.at(0, 0, 0) == 1, ("leading term", src, dst))
            d[dst] = coef
        return d
    def solve(src, dst):
        d = step(src)
        check(d.pop(dst) == 1, ("unit pivot", src))
        e[dst] = t*e[src]-sum(c*e[k] for k, c in d.items())
    solve((1, 1), (2, 2))
    check(e[2, 2] == t*t-(1+q)*s, "W2")
    solve((2, 0), (3, 1))
    solve((2, 2), (3, 3))
    e[4, 0] = z*z-(1+q)*e[2, 2]-(q-q*q)*z-(1+q)*(1+q*q)
    solve((3, 1), (4, 2))
    solve((3, 3), (4, 4))
    solve((4, 0), (5, 1))
    solve((4, 2), (5, 3))
    fourth = e[4, 4]
    expected = t**4-3*s*t*t+s*s+2*t*t-1
    check(all(k >= 1 for i, j, k in (fourth-expected).d), "W4 limit")
    check(all(i+2*j <= 4 for i, j, k in fourth.d), "W4 degree")
    last = t*e[5, 3]
    check(set(step((5, 3))) == {(4, 2), (4, 4), (6, 2), (6, 4)}, "all b positive")
    for pol in (e[2, 2], fourth, last):
        check(all(i % 2 == 0 for i, j, k in pol.d), "odd term leaked")
    for sign in (-1, 1):
        check([p.at(sign, 1, 0) for p in (e[2, 2], fourth, last)] == [0, 0, 1],
              "nondegenerate even amplifier")
    print("PASS symbolic Laurent Satake identities and even amplifier polynomials")


def sym_power(m, a):
    # Column i is the image of e1^(m-i) e2^i in the monomial basis.
    (x, y), (z, w) = a
    return tr([poly_mul([comb(m-i, j)*x**(m-i-j)*z**j for j in range(m-i+1)],
                        [comb(i, j)*y**(i-j)*w**j for j in range(i+1)])
               for i in range(m+1)])


def check_u2():
    # Exact rational SO(2) element and reflection. Its rotation trace
    # on weights +/- j is the Chebyshev recursion, determinant twists retained.
    rot = ((Q(3, 5), Q(-4, 5)), (Q(4, 5), Q(3, 5)))
    refl = diag(1, -1)
    w = [2, Q(6, 5)]
    for i in range(14):
        w.append(Q(6, 5)*w[-1]-w[-2])
    def trace(a):
        return sum(v[i] for i, v in enumerate(a))
    tests = 0
    for m in range(13):
        n = m+1
        r = sym_power(m, rot)
        g = diag(*(Q(1, comb(m, i)) for i in range(n)))
        check(mul(tr(r), mul(g, r)) == g, ("unitarity", m))
        e = tuple(tuple(j*int(i+1 == j) for j in range(n)) for i in range(n))
        f = tuple(tuple((m-j)*int(i == j+1) for j in range(n)) for i in range(n))
        check(bracket(e, f) == diag(*(m-2*j for j in range(n))), ("ladder", m))
        check(mul(tr(e), g) == mul(g, f), ("adjoint", m))
        check(all(e[i][i+1]*f[i+1][i] > 0 for i in range(m)), "connected weights")
        for b in range(-4, 5):
            weights = [(m-i+b, i+b) for i in range(n)]
            check(len({(i % 2, j) for i, j in weights}) == n, "Klingen branching")
            for l, u in product((-1, 1), repeat=2):
                a = scale(sym_power(m, diag(l, u)), Q(l*u)**b)
                check(a == diag(*(Q(l)**i*Q(u)**j for i, j in weights)), "regular signs")
            a = scale(sym_power(m, refl), Q(-1)**b)
            check(mul(mul(a, r), a) == sym_power(m, tr(rot)), "O(2) reflection")
            check(trace(r) == int(m % 2 == 0)+sum(w[j] for j in range(m, 0, -2)),
                  "rotation characters")
            check(trace(mul(a, r)) == int(m % 2 == 0)*Q(-1)**b, "O(2) zero line")
            tests += 1
    print("PASS U(2) ladders, Hermitian norms, torus and both wall restrictions", tests)


def check_two_prime_radicals():
    # Heisenberg triples use integer numerators at common denominator D
    # horizontally and D^2 centrally. Quotient by LEFT integral translations.
    def cell(r):
        return product(range(r), range(r), range(r*r))

    def lift(v, factor):
        x, y, u = v
        return factor*x, factor*y, factor*factor*u

    def compose(a, b, d):
        x, y, u = a
        z, t, v = b
        X, Y, U = x+z, y+t, u+v+x*t-y*z
        # Reduce the two horizontal coordinates in one left translation.
        U -= (X//d)*d*Y-(Y//d)*d*X
        return X % d, Y % d, U % (d*d)

    for p, q in ((3, 5), (5, 3), (3, 7)):
        d = p*q
        # Q_p Q_q, Q_q Q_p and the digit expansion for moving B_p past Q_q.
        for mode in range(3):
            images = set()
            for a in cell(p):
                for b in cell(q):
                    x, y = lift(a, q), lift(b, p)
                    pair = ((x, y), (y, x), (x, b))[mode]
                    images.add(compose(*pair, d))
            check(len(images) == d**4, ("fractional left cosets", p, q, mode))
    print("PASS mixed-prime Heisenberg left residues and dilation digits")


def main():
    tables = check_paths()
    check_spectral_corner()
    check_radical()
    check_elimination()
    check_symbolic()
    check_shift_direction()
    check_tail()
    check_splitting(tables)
    check_even_shell(tables)
    check_quartics(tables)
    check_walls()
    check_singular()
    check_shears()
    check_u2()
    check_level_labels(tables)
    check_two_prime_radicals()
    print("All finite checks passed. They do not certify the analytic or limiting arguments.")


if __name__ == "__main__":
    main()
