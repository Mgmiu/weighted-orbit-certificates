"""Rational Bernstein certificates. Pure Python 3.9+, no dependencies."""
from fractions import Fraction as Q
from itertools import product
from math import comb
from collections import defaultdict


class Poly(dict):
    def __add__(self, other):
        ans = defaultdict(Q, self)
        for k, v in poly(other).items():
            ans[k] += v
        return Poly({k:v for k,v in ans.items() if v})
    __radd__ = __add__
    def __neg__(self):
        return Poly({k:-v for k,v in self.items()})
    def __sub__(self, other):
        return self + (-other)
    def __rsub__(self, other):
        return other + (-self)
    def __mul__(self, other):
        ans = defaultdict(Q)
        for k,v in self.items():
            for j,w in poly(other).items():
                ans[tuple(a+b for a,b in zip(k,j))] += v*w
        return Poly({k:v for k,v in ans.items() if v})
    __rmul__ = __mul__
    def __truediv__(self, other):
        return self * Q(1,other)

def poly(a):
    return a if isinstance(a,Poly) else Poly({(0,0,0,0):Q(a)})

X,Y,Z,VV = [Poly({tuple(int(i==j) for i in range(4)):Q(1)}) for j in range(4)]

def coeffs(P,extra=(0,0,0,0)):
    deg = tuple(max(k[j] for k in P)+extra[j] for j in range(4))
    data = P
    for j,n in enumerate(deg):
        out = defaultdict(Q)
        for k,v in data.items():
            for i in range(k[j],n+1):
                out[k[:j]+(i,)+k[j+1:]] += v*Q(comb(i,k[j]),comb(n,k[j]))
        data = out
    return deg,{k:data[k] for k in product(*(range(n+1) for n in deg))}

def old(first):
    # t=(B/4-xz)/(AB), k=xz/B, e=J/B, w is the segment parameter.
    x,y,z,w=7*X/25,7*Y/25,Z/4,VV
    A,B=1-x,1-y
    K=x*z
    H=B/4-K
    J=K*w if first else K+H*w
    U=B*(B-Q(1,4))+J
    V=B*(A-(Q(1,2) if first else Q(1,4)))+J
    return ((3-6*x)*A*B-4*A*J+12*H*(x-y))*U*V-6*x*B*B*H*V+6*y*A*B*(J-K)*U

def new(b):
    x,y,z=151*X/500,151*Y/500,Z/4
    A,B=1-x,1-y
    return ((1-2*x)*(1-2*x)*A*B+(B-4*x*z)*(x-y)*(1-2*x)-4*x*y*z*A)*(B-b-z)+2*x*B*(1-2*x)*(z-B/4)

def full(left, moving):
    x,y,z,w=151*X/500,151*Y/500,Z/4,VV
    A,B=1-x,1-y
    K=x*z
    H=B/4-K
    J=K*w if left else K+H*w
    V=B*(A-(Q(1,2) if left else Q(1,4)))+J
    U=B*(B-z)-(B/4-J if moving else 0)
    direct = ((3-6*x)*A*B-4*A*J+12*H*(x-y))*U*V+6*y*A*B*(J-K)*U+6*x*B*B*(z-B/4)*V

    # Independently clear the pre-expansion bound, before splitting F's term.
    # A*s-h=(H-B/4+J)/B; R'=1/2-H/(AB).
    # B-g-B*s=U/B+z-H/A.  E=yB/(2V), F=xB/(2U) at the chosen endpoints.
    alt=(((3-6*(x+y))*A*B-4*A*J-(6*A*B-12*H)*(x-y))*U*V
         +6*A*B*y*(H-B/4+J)*U+6*x*B*(A*U+A*B*z-B*H)*V)
    assert direct==alt
    return direct

def check():
    if not __debug__:
        raise RuntimeError('Enable assertions.')
    cases=[('old-left',old(True)),('old-right',old(False)),('new-0',new(Q(0))),('new-1/4',new(Q(1,4)))]
    cases+=[('G-'+('left' if i else 'right')+('-moving' if j else '-fixed'),full(i,j))
            for i,j in product((True,False),repeat=2)]
    total=0
    for name,P in cases:
        deg,c=coeffs(P)
        print(name,deg,len(c),min(c.values()),min(c,key=c.get),sum(v<=0 for v in c.values()))
        assert min(c.values()) > 0
        if name.startswith('G-'):total+=len(c)
    assert total==1536

if __name__=='__main__':
    check()
