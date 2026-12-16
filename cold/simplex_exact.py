# SPDX-License-Identifier: Apache-2.0
"""用二次域中的精确算术认证直线、平面正三角形和正四面体。Python 3 标准库。
No float is used in any assertion. H at fixed levels is obtained by exact
second-order Taylor expansion in 3N coordinate directions and their pair sums.
"""
from fractions import Fraction as F
from itertools import combinations
from dataclasses import dataclass


@dataclass(frozen=True)
class S:
    a: F = F(0)
    b: F = F(0)

    def __add__(self, other):
        t = scalar(other)
        return S(self.a+t.a, self.b+t.b)
    __radd__ = __add__

    def __neg__(self):
        return S(-self.a,-self.b)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, other):
        t = scalar(other)
        return S(self.a*t.a+RAD*self.b*t.b, self.a*t.b+self.b*t.a)
    __rmul__ = __mul__

    def __truediv__(self, other):
        t = scalar(other)
        d = t.a*t.a - RAD*t.b*t.b
        assert d != 0
        return self * S(F(t.a)/d,-F(t.b)/d)

    def __rtruediv__(self, other):
        return scalar(other) / self

    def positive(self):
        if self.b == 0:
            return self.a > 0
        if self.b > 0:
            return self.a >= 0 or RAD*self.b*self.b > self.a*self.a
        return self.a > 0 and self.a*self.a > RAD*self.b*self.b

    def __float__(self):
        return float(self.a)+RAD**.5*float(self.b)


def scalar(t):
    if isinstance(t,S):
        return t
    assert isinstance(t,(int,F))
    return S(F(t))


ZERO = S()
B, MU, TAU = F(6,5), F(1,100), F(21,100)
CASES = [
    ([(0,0,1),(0,0,-1)], 6, S(F(1,2)), 8048536),
    ([(1,-1,0),(0,1,-1),(-1,0,1)], 3, S(F(0),F(1,3)), 28911730),
    ([(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)], 6, S(F(0),F(1,4)), 23053349),
]


def setup(case):
    global P, RAD, T, N, LEN2, G, A, D, X, ENERGY, EDGES
    P, RAD, T, _ = case
    N = len(P)
    LEN2 = dot(P[0],P[0])
    G = (B-F(1,N-1))/(B+1)
    A = N+F(N*(N-1),2)*MU*T
    D = F(N,4)*(1+(N-1)*G*G+(1+(N-1)*MU*T)*(1+(N-1)*MU*T))
    X = 2*D/A
    ENERGY = TAU-A*A/(4*D)
    EDGES = list(combinations(range(N),2))
    assert all(dot(p,p)==LEN2 for p in P)
    for i,j in EDGES:
        q = tuple(a-b for a,b in zip(P[i],P[j]))
        assert T*T == scalar(F(LEN2,dot(q,q)))
        assert F(dot(P[i],P[j]),LEN2) == -F(1,N-1)


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def sub(a,b):
    return tuple(x-y for x,y in zip(a,b))


def add(*terms):
    return tuple(map(sum,zip(*terms)))


def times(u,v):
    return (u[0]*v[0], u[0]*v[1]+u[1]*v[0],
            u[0]*v[2]+u[1]*v[1]+u[2]*v[0])


def scale(c,u):
    return tuple(c*t for t in u)


def invnorm(p,d):
    # Taylor coefficients of |p|/|p+t d| through order two.
    a = F(dot(p,d),dot(p,p))
    return (F(1),-a,3*a*a/2-F(dot(d,d),2*dot(p,p)))


def ray(idx):
    # y_i = P_i + t*d_i, positions in units of R are X*y_i/sqrt(LEN2).
    d = [tuple(int(i*3+j in idx) for j in range(3)) for i in range(N)]
    f = [invnorm(p,v) for p,v in zip(P,d)]
    u = [scale(1/X,v) for v in f]
    outer = list(u)
    terms = [(TAU,F(0),F(0))]
    gravity_quad = ZERO
    for z in u:
        gravity_quad -= z[2]
        terms.extend([scale(-1,z),scale(F(1,4),times(z,z))])
    for i,j in EDGES:
        w = scale(MU*T/X,invnorm(sub(P[i],P[j]),sub(d[i],d[j])))
        gravity_quad -= w[2]
        terms.append(scale(-1,w))
        outer[i] = add(outer[i],w)
        outer[j] = add(outer[j],w)
        dots = (dot(P[i],P[j]),dot(P[i],d[j])+dot(P[j],d[i]),dot(d[i],d[j]))
        c = scale(F(1,LEN2),times(dots,times(f[i],f[j])))
        g = scale(1/(B+1),add((B,0,0),c))
        terms.append(scale(F(1,2),times(times(u[i],u[j]),times(g,g))))
    for v in outer:
        terms.append(scale(F(1,4),times(v,v)))
    v,linear,quad = add(*terms)
    assert v == ENERGY and linear == ZERO
    return quad, gravity_quad


def positive_definite(M):
    # Exact symmetric elimination. Positive pivots are equivalent to M > 0.
    a = [r.copy() for r in M]
    for i in range(len(a)):
        if not a[i][i].positive():
            return False
        for j in range(i+1,len(a)):
            q = a[j][i] / a[i][i]
            for l in range(i+1,len(a)):
                a[j][l] -= q*a[i][l]
    return True


def certify(case):
    setup(case)
    pair_scale = F(N*(N-1),4)
    # k=1 -> 0 has its smallest cost at the largest allowed stretch t=4/3.
    assert (pair_scale*(1-G*G)/(X*X)*F(9,16)-TAU).positive()
    assert (2*TAU-pair_scale*G*G/(X*X)).positive()
    w = MU*T
    assert (TAU-((1+(N-1)*w)*(1+(N-1)*w)-1-(N-1)*w*w)/(4*X*X)).positive()
    inds = range(3*N)
    diagonal = [ray([i]) for i in inds]
    H = [[ZERO for _ in inds] for _ in inds]
    Hg = [[ZERO for _ in inds] for _ in inds]
    for i in inds:
        H[i][i] = 2*diagonal[i][0]
        Hg[i][i] = 2*diagonal[i][1]
    for i,j in combinations(inds,2):
        q,g = ray([i,j])
        H[i][j]=H[j][i]=q-diagonal[i][0]-diagonal[j][0]
        Hg[i][j]=Hg[j][i]=g-diagonal[i][1]-diagonal[j][1]
    H = [[LEN2*a/(X*X) for a in row] for row in H]
    Hg = [[LEN2*a/(X*X) for a in row] for row in Hg]
    R = []
    for x,y,z in P:
        R.extend([(0,z,-y),(-z,0,x),(y,-x,0)])
    orth = []
    for col in zip(*R):
        v = list(map(F,col))
        for w in orth:
            v = sub(v,[z*dot(v,w)/dot(w,w) for z in w])
        if dot(v,v) > 0:
            assert all(dot(row,v) == ZERO for row in H)
            orth.append(v)
    assert len(orth) == (2 if N==2 else 3)
    def projector(i,j):
        return sum(v[i]*v[j]/dot(v,v) for v in orth)
    def test(t):
        return positive_definite([[H[i][j]+projector(i,j)-t*int(i==j)
                                   for j in inds] for i in inds])
    lo, hi = F(case[3],10**8), F(case[3]+1,10**8)
    assert test(lo) and not test(hi)
    print("N =",N,"radius and energy (display only)",float(X),float(ENERGY))
    print("exact: gradient=0, rotations:",len(orth),"positive modes:",3*N-len(orth))
    print("exact:",lo,"< minimum nonrotational curvature <=",hi)
    print("exact: no discrete change of response order lowers the energy here")
    # Let x=t X be the new radius. At its stationary point,
    # t^4 H(t) = H + (t-1) (Hg - c W). The positive cone is convex.
    # This checks the first loss of positive definiteness, not just breathing.
    c = A/(N*X*X*X)
    W = [[int(i==j)-MU*int(i%3==j%3)/(1+N*MU) for j in inds] for i in inds]
    slope = [[Hg[i][j]-c*W[i][j] for j in inds] for i in inds]
    radial = [a for p in P for a in p]
    for i in inds:
        assert all(dot(slope[i],v)==ZERO for v in orth)
        assert dot(H[i],radial) == c*radial[i]
        assert dot(slope[i],radial) == -3*c*radial[i]
    def stable(t):
        return positive_definite([[H[i][j]+projector(i,j)+(t-1)*slope[i][j]
                                   for j in inds] for i in inds])
    numer = {2:133166965,3:126773997,4:121518095}[N]
    left,right = F(numer,10**8),F(numer+1,10**8)
    assert 1 < left < right < F(4,3)
    assert stable(left) and not stable(right)
    def expansion(t):
        return c*(t-1)/t**4
    lnum = {2:10365658,3:7696254,4:5224161}[N]
    assert (expansion(left)-F(lnum,10**8)).positive()
    assert (F(lnum+1,10**8)-expansion(right)).positive()
    print("exact: nonuniform instability at t in",left,right,
          "and lambda in",F(lnum,10**8),F(lnum+1,10**8))
    if N == 2:
        assert (-F(1,2)-ENERGY-F(28589,100000)).positive()
    if N == 3:
        assert (-1-ENERGY-F(15349,100000)).positive()


if __name__ == "__main__":
    for case in CASES:
        certify(case)
