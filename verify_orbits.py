"""Checks for Weighted Orbit Certificates. Run with Python 3.9+ without -O.
Only the standard library is used. Part indices start at 0 in this file.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import product

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")
I = range(3)
cells = list(product((0, 1), repeat=3))


def matrix(p, q, level, rho):
    """Interpolate the (0,0) entry between its two feasible endpoints."""
    lo = max(Q(0), 1 - (1-rho)/max(p, q))
    hi = min(Q(1), rho/max(p, q), (rho*(1-p-q)+p*q)/(p*q))
    assert lo <= hi
    a = lo + level*(hi-lo)
    R = {(0, 0): a, (0, 1): (rho-q*a)/(1-q), (1, 0): (rho-p*a)/(1-p),
         (1, 1): (rho*(1-p-q)+p*q*a)/((1-p)*(1-q))}
    assert 0 <= min(R.values()) <= max(R.values()) <= 1
    for b in (0, 1):
        assert p*R[0, b]+(1-p)*R[1, b] == rho
        assert q*R[b, 0]+(1-q)*R[b, 1] == rho
    return R


def check(p, matrices, rho):
    r = {z: [matrices[i][z[i-2], z[i-1]] for i in I] for z in cells}
    origin = min(cells, key=lambda z: sum(r[z]))
    p = [p[i] if origin[i] == 0 else 1-p[i] for i in I]
    r = {z: r[tuple(u ^ v for u, v in zip(z, origin))] for z in cells}
    w = {z: [3*x/rho-2 for x in r[z]] for z in cells}
    t = [s/(1-s) for s in p]
    a = [-v for v in w[0, 0, 0]]
    H = sum(a)
    m = [(H-v)/2 for v in a]
    case = 0 if H <= 0 else (1 if H <= max(a) else 2)
    L, lam = {}, {}
    for z in cells:
        T = Q(1)
        for i in I:
            if z[i]:
                T *= -t[i]
        y = [Q(1)]*3
        if case == 1:
            i = a.index(max(a))
            y[i] += H*T/w[z][i]
        if case == 2:
            if sum(z) == 0:
                y = [Q(0)]*3
            elif sum(z) == 1:
                i = z.index(1)
                y[i] += t[i]
                for j in I:
                    if j != i:
                        y[j] += T*m[i]/w[z][j]
            elif sum(z) == 2:
                k = z.index(0)
                for j in I:
                    y[j] += T*m[k if j == k else 3-j-k]/w[z][j]
            else:
                for j in I:
                    y[j] += T*m[j]/w[z][j]
        L[z] = y
        lam[z] = rho/3*(sum(w[z])+max(Q(0), H)*T)
        assert min(y) >= 0 and 2*max(y) <= sum(y)
        assert lam[z] >= 0
        assert lam[z] == rho/3*sum(y[i]*w[z][i] for i in I)
        assert lam[z] <= sum(y[i]*(r[z][i]-Q(1, 2)) for i in I)
    for z in cells:
        for i in I:
            if z[i]:
                continue
            other = tuple(int(i == j) | z[j] for j in I)
            assert p[i]*L[z][i]+(1-p[i])*L[other][i] == 1
            assert p[i]*lam[z]+(1-p[i])*lam[other] == r[z][i]
    return case


def grid():
    count = Counter()
    for rho in (Q(3, 4), Q(4, 5), Q(9, 10), Q(1)):
        for p in product((Q(1, 8), Q(1, 4), Q(1, 3), Q(1, 2)), repeat=3):
            for level in product((Q(0), Q(1, 5), Q(1)), repeat=3):
                R = [matrix(p[i-2], p[i-1], level[i], rho) for i in I]
                count[check(p, R, rho)] += 1
    print("Grid:", dict(count), "total", sum(count.values()))
    assert count == {0: 5755, 1: 714, 2: 443}


def mul(*factors):
    """A monomial is a sorted string. Repeated strings encode multiplicities."""
    terms = Counter()
    for row in product(*factors):
        terms[''.join(sorted(''.join(row)))] += 1
    return terms


def polynomial_test():
    # a1=a+b+c, a2=b+c, a3=b-c. l,m,n are nonnegative slacks.
    X = ["bcl", "abcm", "abcn"]           # x_i
    Y = ["abcmn", "abcln", "abccclm"]    # x_j+x_k-a_i
    M = ["bb", "abb", "abbcc"]           # 2m_i
    D = []
    for i in I:
        inner = list(Y[i])+list(mul(X[i-1], X[i-2]).elements())
        D.append(list(mul([""]+list(X[i]), inner).elements()))
    F = mul(*D)
    W = [mul(M[i], D[i-1], D[i-2]) for i in I]
    for i in I:
        # 2 D1 D2 D3 (L_j+L_k-L_i), retaining negative coefficients.
        poly = F.copy()
        poly.update(F)
        poly.update(W[i])
        poly.subtract(W[i-1])
        poly.subtract(W[i-2])
        assert min(poly.values()) >= 0
        print("Polynomial", i+1, "positive terms", len(+poly))
        assert len(+poly) == (3361, 3364, 3363)[i]


def example():
    # The two small vertices have labels 6,7. Arcs run X->Y->Z->X.
    def edge(i, x, y):
        if x >= 6 or y >= 6:
            return (x >= 6) != (y >= 6)
        return (y-x) % 3 != int(i == 2)
    for i, x in product(I, range(8)):
        assert sum(edge(i, x, y) for y in range(8)) == 6
        assert sum(edge((i-1) % 3, y, x) for y in range(8)) == 6
    deg = Counter()
    for z in product(range(8), repeat=3):
        if all(edge(i, z[i], z[(i+1) % 3]) for i in I):
            deg.update(enumerate(z))
    assert all(deg[i, v] == (24 if v >= 6 else 28)
               for i, v in product(I, range(8)))
    print("Order-24 example passed.")


if __name__ == '__main__':
    example()
    polynomial_test()
    grid()
