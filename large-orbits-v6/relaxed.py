"""Exact Bernstein certificates and tests for the exceptional-line theorem."""
from positive_bounds import X,Y,U,V,M,coeff
from fractions import Fraction as Q
from arrays import make
from itertools import product
from random import Random
eps=Q(1,32)
I=range(3)
half=Q(1,2)
alpha=Q(3,8)
def bounds(width,lm,box=None):
    x,y=width*X,width*Y
    u,v,m=U-half,V-half,lm+(half-lm)*M
    if box=='u':u=(1+eps)*U/2-eps/2
    if box=='m':m=(1+eps)*M/2-eps/2
    A,B=1-x,1-y
    P=(1-x-y)/4+x*y*m
    def rat(x,u,hi):
        if not hi:return (u+m,1-2*x*(u+m))
        return (u+m-2*x*(u-half)*(u+half),(1-2*x*(u-half))*(1-2*x*(u+half)))
    for h,j in [(1,1),(0,0),(0,1)]:
        r,d=rat(x,u,h);s,f=rat(y,v,j)
        T=-(u+v+m)*d*f+(half-2*x*u)*r*f+(half-2*y*v)*s*d
        if box:
            yield 'cap-'+box,(P-Q(7,8)*eps*x*y)*d*f-Q(5,4)*x*y*T
            return
        if h==1:
            yield 'upper',A*B*(P-Q(25,8)*eps*x*y*(1-u-v))*d*f-Q(5,8)*x*y*(A*B*T+2*P*(A*r*f+B*s*d))
        else:
            yield 'lower'+str(j),A*B*(P-Q(25,16)*eps*x*y)*d*f+Q(5,8)*x*y*(A*B*T+2*P*(A*r*f-B*s*d))

def check():
    total=zeros=0
    for width,lm in [(Q(5,16),-half),(Q(1,3),-Q(3,10))]:
        for box in [None,'u','m']:
            for name,p in bounds(width,lm,box):
                deg,num,small,arg,nzero=coeff(p)
                assert small>=0 and (not nzero or (name=='upper' and arg==deg))
                total+=num;zeros+=nzero
                print('relaxed',width,name,deg,num,small,nzero)
    print('relaxed coefficients, zeros',total,zeros)
    assert total==5024 and zeros==1

def test(P,core):
    D=[[Q(3,4)]*len(p) for p in P]
    r=make(P,lambda i,a,b:core[i][a,b],D)
    q=[p[0] for p in P]
    assert min(q)>=Q(2,3)
    cells=list(product(*(range(len(p)) for p in P)))
    W={};L=[{} for i in I];bad={}
    def line(table,x,i):
        return sum(P[i][k]*table[x[:i]+(k,)+x[i+1:]] for k in range(1,len(P[i])))
    def density(x):
        return [r[i][x[i-2],x[i-1]] for i in I]
    for x in sorted(cells,key=lambda v:v.count(0)):
        d=density(x)
        zeros=[i for i in I if x[i]==0]
        if not zeros:
            H=sum(d)-3*half
            bad[x]=int(H<0)
            W[x]=alpha*max(H,0)
            for l in L:l[x]=alpha*(1-bad[x])
            continue
        i=zeros[0]
        W[x]=(d[i]-line(W,x,i))/q[i]
        for k in zeros:L[k][x]=(1-line(L[k],x,k))/q[k]
        if len(zeros)==1:
            j,k=i-2,i-1
            assert line(bad,x,i)<=eps*(1-q[i])
            assert W[x]>=0
            b=(W[x]-L[i][x]*(d[i]-half))/(d[j]+d[k]-1)
            L[j][x]=L[k][x]=b
        if len(zeros)==2:
            i=3-sum(zeros)
            L[i][x]=(W[x]-sum(L[k][x]*(d[k]-half) for k in zeros))/(d[i]-half)
            assert L[i][x]<=Q(3,2)
    for x in cells:
        d=density(x);y=[l[x] for l in L]
        assert W[x]>=0 and min(y)>=0 and max(y)*2<=sum(y)
        assert W[x]==sum(y[i]*(d[i]-half) for i in I)
        for i in I:
            if x[i]:continue
            assert line(W,x,i)+q[i]*W[x]==d[i]
            assert line(L[i],x,i)+q[i]*L[i][x]==1
    return len(cells),sum(bad.values())

def run():
    check()
    P=[[Q(2,3),Q(1,6),Q(1,6)]]*2+[[Q(2,3),Q(1,3)]]
    core=[{(a,b): Q(1,14) if i==2 and a==b else Q(1) for a in range(1,len(P[i-2]))
           for b in range(1,len(P[i-1]))} for i in I]
    assert test(P,core)==(18,0)
    P=[[Q(2,3),Q(1,96),Q(31,96)]]*3
    core=[{(a,b): Q(0) if a==b==1 else Q(1) if a==b else Q(3,4)
           for a,b in product((1,2),repeat=2)} for i in I]
    assert test(P,core)==(27,1)
    print('relaxed: 1/14 and empty-pair examples PASS')
    rng=Random(5139)
    total=0
    for _ in range(250):
        P=[]
        for i in I:
            p=Q(rng.randint(1,32),96)
            frac=Q(rng.randint(1,4),128)
            P.append([1-p,p*frac,p*(1-frac)])
        core=[{(a,b): Q(rng.randint(2,9),20) if a==b==1 else Q(rng.randint(15,19),20)
               for a,b in product((1,2),repeat=2)} for i in I]
        assert test(P,core)==(27,1)
        total+=27
    print('relaxed: 250 further arrays, cells',total)
if __name__=='__main__':run()
