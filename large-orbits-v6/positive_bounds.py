from fractions import Fraction as Q
from itertools import product
from math import comb, prod, lcm
from collections import defaultdict
class Poly(dict):
    def __add__(self, other):
        ans = defaultdict(Q, self)
        for k, v in poly(other).items():ans[k] += v
        return Poly({k:v for k,v in ans.items() if v})
    __radd__ = __add__
    def __neg__(self):return Poly({k:-v for k,v in self.items()})
    def __sub__(self, other):return self + (-other)
    def __rsub__(self, other):return other + (-self)
    def __mul__(self, other):
        ans = defaultdict(Q)
        for k,v in self.items():
            for j,w in poly(other).items():ans[tuple(a+b for a,b in zip(k,j))] += v*w
        return Poly({k:v for k,v in ans.items() if v})
    __rmul__ = __mul__
    def __truediv__(self, other):return self*Q(1,other)
def poly(a):return a if isinstance(a,Poly) else Poly({(0,)*5:Q(a)})
X,Y,U,V,M=[Poly({tuple(int(i==j) for i in range(5)):Q(1)}) for j in range(5)]
def coeff(P,extra=(0,)*5):
    deg=tuple(max(k[i] for k in P)+extra[i] for i in range(5))
    den=lcm(*(v.denominator for v in P.values()))
    data={k:int(v*den) for k,v in P.items()}
    for j,n in enumerate(deg):
        div=lcm(*(comb(n,i) for i in range(n+1)))
        den*=div
        out=defaultdict(int)
        for k,v in data.items():
            r=v*(div//comb(n,k[j]))
            for i in range(k[j],n+1):out[k[:j]+(i,)+k[j+1:]]+=r*comb(i,k[j])
        data=out
    assert len(data)==prod(i+1 for i in deg)
    return deg,len(data),Q(min(data.values()),den),min(data,key=data.get),sum(v==0 for v in data.values())
def polys(low,box=None):
    x,y=X/3,Y/3
    u,v,m=[low+(Q(1,2)-low)*i for i in (U,V,M)]
    if box=="u":u=U/2
    if box=="m":m=M/2
    A,B=1-x,1-y
    P=(1-x-y)/4+x*y*m
    def rat(x,u,hi):
        if not hi:return (u+m,1-2*x*(u+m))
        return (u+m-2*x*(u+low)*(u+Q(1,2)),(1-2*x*(u+low))*(1-2*x*(u+Q(1,2))))
    for h,j in [(1,1),(0,0),(0,1)]:
        r,d=rat(x,u,h);s,f=rat(y,v,j)
        T=-(u+v+m)*d*f+(Q(1,2)-2*x*u)*r*f+(Q(1,2)-2*y*v)*s*d
        if h==1:
            if box:yield 'cap-'+box,P*d*f-Q(5,4)*x*y*T
            yield 'upper',A*B*P*d*f-Q(5,8)*x*y*(A*B*T+2*P*(A*r*f+B*s*d))
        else:
            yield 'lower'+str(j),A*B*P*d*f+Q(5,8)*x*y*(A*B*T+2*P*(A*r*f-B*s*d))

def check():
    if not __debug__:raise RuntimeError('Enable assertions.')
    L=-Q(3,8)
    cases=list(polys(L))+[next(polys(L,box)) for box in ('u','m')]
    total=zeros=0
    for name,P in cases:
        deg,count,small,arg,nzero=coeff(P)
        print(name,deg,count,small,arg,'zeros',nzero)
        assert small>=0
        total+=count
        zeros+=nzero
    assert total==1987 and zeros==1
if __name__=='__main__':
    check()
