"""Exact checks of three finite algebraic steps. No simulation or fitted input."""
from fractions import Fraction as Q
from itertools import product

BITS = range(2)
K = ((2, 1), (1, 2))  # after a common rescaling of a Z2 interaction
M = ((0, 1), (-1, 0))


def transpose(A):
    return list(zip(*A))


def mult(A, B):
    return [[sum(x*y for x, y in zip(a,b)) for b in transpose(B)] for a in A]


def det(A):
    if not A:
        return Q(1)
    return sum((-1)**j * v * det([row[:j] + row[j+1:] for row in A[1:]])
               for j, v in enumerate(A[0]))


def inv2(A):
    return [[Q(A[1][1],det(A)), -Q(A[0][1],det(A))],
            [-Q(A[1][0],det(A)), Q(A[0][0],det(A))]]


def kron(A, B):
    return [[a*b for a in row for b in col] for row in A for col in B]


def cut(h, v):
    if h == 1:
        return K
    return [[sum(K[x][z]*v[z]*K[z][y] for z in BITS) for y in BITS] for x in BITS]


def change(D, t):
    return [[D[i][j]+t*M[i][j] for j in BITS] for i in BITS]


def verify_surface():
    # Two disjoint patches in each slab, two choices of middle exterior.
    # Each 2x2 skew perturbation has relative norm squared 1+t^2/det(D).
    strengths = [Q(-1,3), Q(-1,5), Q(0), Q(1,7), Q(1,4)]
    n = 0
    for h in [1,2]:
        for a,b in product(strengths, repeat=2):
            old = [[Q(0)]*4 for _ in range(4)]
            new = [[Q(0)]*4 for _ in range(4)]
            cap = Q(1)
            for v,w in [((2,3),(3,4)),((5,1),(1,2))]:
                D,E = cut(h,v),cut(h,w)
                R,S = change(D,a),change(E,b)
                q = (1+a*a/det(D))*(1+b*b/det(E))
                cap = max(q, cap)
                base, changed = kron(D,E),kron(R,S)
                assert mult(mult(transpose(changed),kron(inv2(D),inv2(E))),changed) == [
                    [q*x for x in row] for row in base]
                for i,j in product(range(4),repeat=2):
                    old[i][j] += base[i][j]
                    new[i][j] += changed[i][j]
            # Relative norm bound after the common exterior average.
            A = [list(old[i])+list(new[i]) for i in range(4)]
            A += [list(transpose(new)[i])+[cap*x for x in old[i]] for i in range(4)]
            # Rational PSD via unpivoted Schur complements, handling zero pivots.
            while A:
                p = A[0][0]
                assert p >= 0
                if p == 0:
                    assert not any(A[0])
                A = [[A[i][j]-(A[i][0]*A[0][j]/p if p else 0)
                      for j in range(1,len(A))] for i in range(1,len(A))]
            n += 1
    return n


def verify_adjacent():
    # Expand K(x,y)=1+1{x=y} into three real features and invert the inward
    # K-transform on each feature-weighted test. Check both exterior links.
    features = ((1,1),(1,0),(0,1))
    def replace(F,H,p):
        h = [sum(K[x][z]*H[x]*p[x]*F[x][z] for x in BITS) for z in BITS]
        r = mult(inv2(K),[[u] for u in h])
        return [r[x][0]/H[x] for x in BITS]

    count = 0
    for z,w in product(BITS,repeat=2):
        for H,J in product(((2,3),(4,1),(5,7)),repeat=2):
            tests = [[[int((i,j)==at) for j in BITS] for i in BITS]
                     for at in product(BITS,repeat=2)]
            for F,G in product(tests, repeat=2):
                lhs = sum(K[x][z]*H[x]*K[x][y]*J[y]*K[y][w]*F[x][z]*G[y][w]
                          for x,y in product(BITS, repeat=2))
                rhs = 0
                for p in features:
                    A,B = replace(F,H,p),replace(G,J,p)
                    rhs += sum(K[x][z]*H[x]*K[x][y]*J[y]*K[y][w]*A[x]*B[y]/K[x][y]
                               for x,y in product(BITS, repeat=2))
                assert lhs == rhs
                count += 1
    return count


def verify_nonuniform():
    # Check the deterministic adaptive choice used for the Jensen lower bound.
    # Here C^2=1/det(K), ||u||=1, and the real test takes -1,0,1.
    eps = Q(1,4)
    c2 = Q(1,det(K))
    idx = 0
    for r in range(13):
        for s in range(13-r):
            mean, second = Q(r-s,12), Q(r+s,12)
            t = eps*mean
            assert abs(t) <= Q(1,2)
            assert t*mean-t*t*second-c2*t*t/2 >= eps*mean*mean/2
            idx += 1
    return idx


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O to keep the exact assertions active.")
    print("Two-patch relative bounds with distinct strengths and mixed exterior:",verify_surface())
    print("Depth-one bond integrals after exact cancellation:",verify_adjacent())
    print("Adaptive Jensen estimates on a rational probability grid:",verify_nonuniform())
    print("All exact checks passed.")
