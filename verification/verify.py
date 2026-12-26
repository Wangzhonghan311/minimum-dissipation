"""Exact checks for the companion data and scalar inequalities. Python 3.9+.

Usage: python3 -I -S -B verify.py [--self-test]
No floating-point arithmetic enters an assertion. This code checks a finite
realization and constants. The proof over all finite competitors is analytic.
"""
import json
import sys
from copy import deepcopy
from fractions import Fraction as F
from math import comb, factorial
from pathlib import Path

if not __debug__:
    raise SystemExit("Run without -O.")


def matrix(data, name, m, n):
    a = [list(map(F, row)) for row in data[name]]
    assert len(a) == m and all(len(r) == n for r in a), 'dimensions'
    return a


def mul(a, b):
    assert len(a[0]) == len(b)
    cols = list(zip(*b))
    return [[sum(x*y for x, y in zip(row, col) if x and y)
             for col in cols] for row in a]


def solve(a, b):
    # Here -S is strictly row diagonally dominant, with real positive diagonal.
    n = len(a)
    c = [x+y for x, y in zip(a, b)]
    for k in range(n):
        pivot = c[k][k]
        assert pivot > 0
        c[k] = [x/pivot for x in c[k]]
        for j in range(n):
            v = c[j][k]
            if v and j != k:
                c[j] = [x-v*y for x, y in zip(c[j], c[k])]
    z = [r[n:] for r in c]
    assert mul(a, z) == b
    return z


def verify_model(data, verbose=True):
    gam = F(data['clock_scale'])
    m = F(data['marker_exit'])
    assert data['N'] == 2 and F(data['xi']) == F(1, 10**80), 'parameters'
    assert m == F(1, 16) and gam == F(data['xi'])/16, 'clock'
    A = matrix(data, 'ordinary_A', 40, 40)
    X = matrix(data, 'X', 41, 4)
    Y = matrix(data, 'Y', 4, 41)
    J = matrix(data, 'J', 4, 4)
    assert J == [[int((i^1) == j) for j in range(4)] for i in range(4)], 'pairing'
    assert X[0] == [1, 0, 0, 0] and Y[0] == [1] + [0]*40, 'marker'
    assert all(row[0] == 0 for row in X[1:]+Y[1:]), 'marker'
    assert all((X[i][j] > 0 and Y[j][i] > 0) or X[i][j] == Y[j][i] == 0
               for i in range(41) for j in range(4)), 'ports'
    assert all(sum(r) <= 4 and m <= 1-gam*r[i] <= F(9, 8)
               for i, r in enumerate(A)), 'stability'
    assert all(A[i][j] >= 0 and (A[i][j] > 0) == (A[j][i] > 0)
               for i in range(40) for j in range(40) if i != j), 'reciprocity'
    C = mul(mul(X, J), Y)
    assert all((C[i][j] > 0) == (C[j][i] > 0) for i in range(41)
               for j in range(41)), 'switch graph'
    adj = [{j for j, a in enumerate(r) if a > 0} for r in C]
    seen = {0}
    for _ in range(41):
        seen |= set().union(*(adj[i] for i in seen))
    assert len(seen) == 41 and any(i in adj[i] for i in seen), 'connectivity'
    if verbose:
        print('PASS 82 states, reciprocal edges, connected two-colour lift, exit bounds')

    # The variable is u=gamma*t. The roots with multiplicities annihilate
    # 1, F, G, F^2, FG, G^2. F=4*exp(-u/2)-(3+u)*exp(-u);
    # G=exp(2*u)/9+(8/9+2*u/3)*exp(-u).
    roots = [-2]*3+[F(-3, 2)]*2+[-1]*2+[F(-1, 2), 0, 1, 1, F(3, 2), 2, 4]
    order = len(roots)
    f = [4*F(-1, 2)**n+(n-3)*(-1)**n for n in range(order)]
    g = [F(2**n+(8-6*n)*(-1)**n, 9) for n in range(order)]

    def leibniz(x, y, n):
        return sum(comb(n, i)*x[i]*y[n-i] for i in range(n+1))

    y = [r[1:] for r in Y[1:]]
    x = [r[1:] for r in X[1:]]
    v = x
    for n in range(order):
        ff, fg, gg = leibniz(f, f, n), leibniz(f, g, n), leibniz(g, g, n)
        desired = [[int(n == 0)+f[n]+4*g[n], f[n], g[n]],
                   [f[n], ff+f[n]+4*fg, fg], [g[n], fg, gg]]
        assert mul(y, v) == desired, 'transfer'
        v = mul(A, v)
    v = x
    for a in roots:
        av = mul(A, v)
        v = [[b-a*c for b, c in zip(r, s)] for r, s in zip(av, v)]
    assert all(c == 0 for r in v for c in r), 'annihilator'
    if verbose:
        print('PASS transfer at all times: common ODE of order 14 and 126 initial data')

    negS = [[m]+[F(0)]*40] + [[F(0)]+[int(i == j)-gam*a
             for j, a in enumerate(r)] for i, r in enumerate(A)]
    mat = mul(mul(Y, solve(negS, X)), J)
    trial = [[F(a)] for a in data['perron_trial']]
    assert len(trial) == 4 and min(v[0] for v in trial) > 0, 'Perron vector'
    ratios = [v[0]/u[0] for v, u in zip(mul(mat, trial), trial)]
    assert 8 < min(ratios) <= max(ratios) < 17, 'Perron range'
    assert max(ratios)-min(ratios) < F(1, 10**110), 'Perron width'
    if verbose:
        print('PASS rational Perron interval in (8,17), width below 1e-110')


def exp_bounds(x, n=150):
    # Taylor polynomial at x>=0 and a geometric upper bound on its tail.
    x = F(x)
    assert 0 <= x < n+2
    term = total = F(1)
    for j in range(1, n+1):
        term *= x/j
        total += term
    return total, total+term*x/(n+1)/(1-x/(n+2))


def neg(x):
    a, b = exp_bounds(x)
    return 1/b, 1/a


def exact_side():
    m = F(1, 16)
    assert neg(m)[0]-neg(1)[1] > F(1, 2) and exp_bounds(1)[1] < 3
    assert neg(1)[0]*(1-neg(F(1, 32))[1]) > F(1, 100)
    assert neg(1)[0]-neg(2)[1] > F(1, 5)
    assert F(1, 4*4*100**2) > F(2, 10**6)
    assert F(1, 4*4*5**2) > F(1000, 10**6)
    assert 2*(9+3*2)*4**2 == 480 and F(1, 4)+F(3*480, 2) < 721
    assert 600*100+2*5*100**2 < 10**6
    assert 12*10**6*F(7, 4)**2 < 10**9 and F(9, 8)*481*10**9 < 10**20
    assert 16*5 >= 8**2 and 16*(1+F(40, 7)) < 11**2
    assert 4*F(4, 3) < F(25, 4) and F(4, 3)*F(40, 7) < 9
    assert 2*m/44**2/17**3/m**2 > F(1, 10**6)
    lhs = neg(F(25, 4))[0]/10**6
    rhs = 2*neg(F(49, 2))[1]+F(49, 10**19)+2*10**6*(F(1, 10**17)+F(1, 10**16))
    assert lhs > F(19304, 10**13) > F(2658, 10**13) > rhs
    print('PASS exact side: at T=50 the two necessary bounds are incompatible')


def approximation_side():
    a = F(1, 4096)
    R = 2*a/(1-F(1, 32))+a*a/(1-F(1, 1024))**2
    RD = 3*(2*a/(1-F(3, 32))+a*a/(1-F(3, 1024))**2)
    assert R < F(1, 100) and RD < F(1, 100) and RD/(1-R) < F(1, 500)
    assert 6*a/(1-F(3, 32))**2 < 1 and 2*a/(1-F(1, 32))**2 < F(1, 100)
    assert exp_bounds(F(7, 10))[0] > 2
    beta = F(7, 8)
    assert 2/beta < 4 and 2/beta+F(1, 8)/beta**2 < 3
    assert 4/beta + 2*3*20*a*2*F(32, 31)**3 < 10
    assert 4/beta + 2*3*20*a*6*F(32, 31)**4 < 10
    assert 2*10**4*2*factorial(4)*7**5 < 10**11
    assert F(9,8)*10**8*100*F(15,10**230) < F(1,10**200)
    assert 4*20 + 5 + 4*20 < 200
    assert F(2, 8)*2*4*200*4 <= 2000
    assert F(2, 8)*2*4*10*4 <= 80
    assert 4*20*2 <= 200
    assert F(9, 8)*(80+2000*5+200*12) < 2*10**4
    assert 2*10**4*2*factorial(3)*7**4 < 10**9
    print('PASS positive floors, Poisson step counts, both endpoints and geometric tail')


def cubic_identity():
    # The two polynomials have individual degrees at most (2,6,2) in (a,b,r).
    # Exact agreement on this full interpolation grid proves the identity.
    for a in range(3):
        for b in range(7):
            for r in range(3):
                q = [1]
                for root in [a, b, r]*2:
                    q = [x-root*y for x, y in zip([0]+q, q+[0])]
                left = sum(v*b**j*(j**3+6*j**2+18*j+24)
                           for j, v in enumerate(q))
                right = (18*b**2*(b-a)**2*(b-r)**2
                      + 12*b**3*((b-a)*(b-r)**2+(b-a)**2*(b-r)))
                assert left == right, 'cubic identity'
    print('PASS cubic identity by exact polynomial interpolation in three variables')


def six_windows(root=F(1, 2)):
    # Q(y)=(y-a)^2(y-b)^2(y-root)^2, a=exp(-1/16), b=exp(-1).
    # Derive signs with intervals; never subtract rounded near-equal numbers.
    low, high = neg(1)
    assert F(1, 3) < low <= high < F(3, 8)
    assert neg(F(1, 16))[0]-high > F(1, 2)
    assert root-high > F(1, 8) and low/(root-low) > 2, 'six-window sign'
    assert F(1, 9)*2*F(1, 4)*F(1, 64)*3 > F(1, 400)
    assert F(16, 44*17) > F(1, 50) and F(5, 17) > F(1, 4)
    assert F(15, 12)*F(1, 50)**2 >= F(1, 2000)
    assert F(1, 12)+F(1, 24) <= F(1, 8)
    assert F(1, 3)+F(9, 24) < 1
    # Linear Taylor part and the quadratic terms in Delta F, Delta G.
    assert (2*3*100**2+6*100**2)*F(9, 8) < 10**6
    assert 100**2*(F(1, 6)+F(1, 2))**2+4*100**2*F(1, 12) < 10**6
    err = F(9, 8)*10**6*(factorial(5)*F(4, 3)**6 +
                            F(1, 16)**2*factorial(7)*F(4, 3)**8)
    assert err < 2*10**9
    margin = F(1, 16*2000*400) - 64*2*10**9*F(1, 10**20)
    assert margin > F(5, 10**8)
    assert margin-64*F(1, 10**10) > F(4, 10**8)
    assert F(4, 10**8)/(3*64*16**3) > F(1, 10**14)
    print('PASS six no-switch probabilities: certified W >= 1e-14 xi^3 for gamma <= 1e-20')


def examples():
    assert exp_bounds(F(231, 100))[0] > 10 and 12+240*F(231, 100) < 567
    for n, xi, k, top in [(2, F(1, 10**80), 567, F(15, 10**230)),
                           (1000, F(1), 1010, F(1, 10**289))]:
        theta = xi**(n+1)/2**n
        assert theta/xi**2 <= F(1, 10**37)
        assert 10**9*k*theta < top < xi**2/10**19
        if n == 2:
            assert xi/16 <= F(1, 10**20) and xi**3/10**14 == F(1, 10**254)
    assert 16+3*8 == 40 and 20*40 == 800
    assert F(800*(2*17+2), 8) <= 10**4 and 800*2*10**4 < 2*10**7
    assert F(9, 8)*(2*10**7+F(10**4+1600, 2)) < 10**8
    assert 2*10**4*(16**3+3*F(4, 3)**3) < 10**8
    assert F(100, 2**34-1) < F(1, 1000)
    print('PASS both parameter choices, local TV and state-entropy arithmetic')


def self_test(data):
    def must_fail(test, reason):
        try:
            test()
        except AssertionError as e:
            if str(e) == reason:
                return
            raise
        raise AssertionError('Undetected change: '+reason)
    for key, i, j, value, reason in [
        ('clock_scale', None, None, '1/16', 'clock'),
        ('J', 0, 1, '0', 'pairing'),
        ('X', 1, 1, '0', 'ports'),
        ('ordinary_A', 1, 0, '0', 'reciprocity'),
        ('X', 1, 2, '1', 'transfer'),
        ('perron_trial', 0, None, '1', 'Perron range')]:
        d = deepcopy(data)
        if i is None:
            d[key] = value
        elif j is None:
            d[key][i] = value
        else:
            d[key][i][j] = value
        must_fail(lambda: verify_model(d, False), reason)
    must_fail(lambda: six_windows(F(3, 4)), 'six-window sign')
    print('PASS seven negative controls rejected at the intended checks')


if __name__ == '__main__':
    obj = json.loads(Path(__file__).with_name('target82.json').read_text(encoding='utf8'))
    verify_model(obj)
    exact_side()
    approximation_side()
    cubic_identity()
    six_windows()
    examples()
    if '--self-test' in sys.argv:
        self_test(obj)
