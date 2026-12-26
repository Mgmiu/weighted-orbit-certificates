"""Six-variable rational Bernstein check for unequal orbit sizes.
The polynomial arithmetic is the six-coordinate variant of positive_bounds.py.
"""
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
def poly(a):return a if isinstance(a,Poly) else Poly({(0,)*6:Q(a)})
X,Y,U,V,M,N0=[Poly({tuple(int(i==j) for i in range(6)):Q(1)}) for j in range(6)]
def coeff(P,extra=(0,)*6):
    deg=tuple(max(k[i] for k in P)+extra[i] for i in range(6))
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
H=Q(1,2)
def polys(dense,k,bound=H):
 w=M/2;W=N0/2;g=1+w;G=1+W
 x=w*X*bound;y=W*Y*bound
 p=w-x;q=W-y;z=U
 t=3*k/2
 a=V/2 if dense else (1+V)/2
 r=1-2*a if dense else 0
 D=2+r if dense else 1
 l=3*k*r
 tilt=0 if dense else 4*a-2
 R=(1+w*W)/4-a*(x*y+p*q*z)
 m=3*g*G/4-G*(w-a*x)-g*(W-a*y)+t*(r*w*W+(1-r)*p*q*(1-z))
 def side(x,p,y,q):
    w=x+p;g=1+w;h=(1-w)/4
    h1=h+a*x
    A=g*D-(k*x*D+l*p if dense else 0)
    Z=2*h1
    P=(g*(1-a)-t*r*w)*D-A*(H-a)
    def F(j):
        v=x+j
        den=2*h+a*v
        N=(g/2-k*(w-v)-t*r*v)*D+l*v/2
        return N+tilt*D*(j-x)*(h+a*j),den
    f,d=F(p*z)
    f0,d0=F(0)
    fy,dy=F(p)
    B=[]
    for tag,N,E in [('J',f,d),('C',(1-z)*f0*dy+z*fy*d0,d0*dy)]:
        B.append((tag,((1+y+q)*D*Z-y*P)*E-Z*q*N,Z*E))
    return h1,B
 u,S=side(x,p,y,q)
 v,T=side(y,q,x,p)
 for i,A,B in S:
    for j,C,E in T:
        L=A*E;N=C*B;den=D*B*E
        K=m*den-u*L-v*N
        yield i+j+'lo',K-R*(L-N)
        if i<=j:
            yield i+j+'hi',R*(L+N)-K
            yield i+j+'cap',3*R*den/2-K
def run():
 total=zeros=0
 for dense in (True,False):
    for k in (H,Q(9,7)):
        count=zero=0
        for name,p in polys(dense,k):
            deg,n,v,arg,nz=coeff(p)
            assert v>=0, (dense,k,name,v,arg)
            assert not nz or name.endswith('lo')
            count+=n
            zero+=nz
        print('unequal Bernstein (dense, k, count, zeros)',dense,k,count,zero)
        total+=count
        zeros+=zero
 assert (total,zeros)==(869878,24)
 print('unequal total, positive, zero',total,total-zeros,zeros)
if __name__=='__main__':run()
