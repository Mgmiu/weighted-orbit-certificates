from positive_bounds import Poly, X,Y,U,V,M,poly
from fractions import Fraction as Q
from math import comb
from collections import defaultdict
H=Q(1,2)
def generate(T,x,y,z,a,k,dense):
    w=x+y
    g=T+w
    h=(T-w)/4
    t=3*k/2
    R=(T*T+w*w)/4-a*(x*x+y*z)
    u=h+a*x
    r=1-2*a if dense else 0
    D=2+r if dense else 1
    l=3*k*r
    b=0 if dense else 4*a-2
    A=g*D-(k*x*D+l*y if dense else 0)
    Z=2*u
    P=(g*(1-a)-t*r*w)*D-A*(H-a)
    if dense:yield 'same',2*T*P-A*Z
    def F(j):
        v=x+j
        den=2*h+a*v
        N=(g/2-k*(w-v)-t*r*v)*D+l*v/2
        return T*N+b*D*(j-x)*(h+a*j),den
    f,d=F(z)
    v=x+z
    yield 'cross',2*f-b*D*(z-x)*d-((g-k*(w-v))*D-l*v)*d
    m=g*(3*T/4-5*w/4+2*a*x)+t*(y*(y-z)*(1-r)+r*w*w)
    f0,d0=F(0)
    fy,dy=F(y)
    for tag,N,B in [('J',y*f,d),('C',(y-z)*f0*dy+z*fy*d0,d0*dy)]:
        # d_U=G/(D Z B T^2)
        G=(T*g*D*Z-T*x*P)*B-Z*N
        yield tag+'lo',m*T*D*Z*B-2*u*G
        yield tag+'hi',2*(R+T*u)*G-m*T*T*D*Z*B
def bern(p):
    d=max(e[4] for e in p)
    n=max(sum(e[:4]) for e in p)
    out=defaultdict(Q)
    for e,c in p.items():
        assert sum(e[:4])==n
        for j in range(e[4],d+1):
            out[e[:4]+(j,)]+=c*comb(d-e[4],j-e[4])
    return n,d,out
def run():
 total=zero=0
 for dense in (True,False):
    for k in (Q(3,8),Q(9,7)):
        for name,p in generate(X+Y+U+V,X/2,(Y+U)/2,Y/2,M/2 if dense else (1+M)/2,k,dense):
            if not dense and name=='cross':p=p*(X+Y+U+V)
            if not dense and name.endswith('hi'):
                n,d,out=bern(p)
                p=p-Poly({(n-1,0,0,0,d):Q(9,32) if name=='Jhi' else Q(27,128)})*((X+Y+U+V+(X+Y+U)/2)/4-(1+M)*X/4)
            n,d,out=bern(p)
            neg=[(e,v) for e,v in out.items() if v<0]
            assert not neg
            count=comb(n+3,3)*(d+1)
            nz=count-sum(v>0 for v in out.values())
            print('theta',int(dense),k,name,n,d,count,nz)
            total+=count
            zero+=nz
 assert (total,zero)==(8344,119)
 print('theta coefficients total, positive, zero',total,total-zero,zero)
if __name__=='__main__':run()
