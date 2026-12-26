"""Cell-by-cell tests of the positive construction. Exact arithmetic only."""
from fractions import Fraction as Q
from itertools import product
from arrays import make
I=range(3)
half=Q(1,2)

def test(P,core,c,d0):
    D=[[Q(3,4)]*len(p) for p in P]
    r=make(P,lambda i,a,b:core[i][a,b],D)
    q=[p[0] for p in P]
    cells=list(product(*(range(len(p)) for p in P)))
    M={}
    L=[{} for i in I]
    def line(table,x,i):
        return sum(P[i][k]*table[x[:i]+(k,)+x[i+1:]] for k in range(1,len(P[i])))
    def density(x):
        return [r[i][x[i-2],x[i-1]] for i in I]
    for x in sorted(cells,key=lambda v:v.count(0)):
        d=density(x)
        zeros=[i for i in I if x[i]==0]
        if not zeros:
            a0=c if min(d)==1 else d0
            M[x]=a0*(sum(d)-3*half)
            for l in L:l[x]=a0
            continue
        i=zeros[0]
        M[x]=(d[i]-line(M,x,i))/q[i]
        for k in zeros:L[k][x]=(1-line(L[k],x,k))/q[k]
        if len(zeros)==1:
            j,k=i-2,i-1
            b=(M[x]-L[i][x]*(d[i]-half))/(d[j]+d[k]-1)
            L[j][x]=L[k][x]=b
        if len(zeros)==2:
            i=3-sum(zeros)
            L[i][x]=(M[x]-sum(L[k][x]*(d[k]-half) for k in zeros))/(d[i]-half)
    for x in cells:
        d=density(x)
        y=[l[x] for l in L]
        assert M[x]>=0 and min(y)>=0 and max(y)*2<=sum(y),(P,core,x,y,M[x])
        assert M[x]==sum(y[i]*(d[i]-half) for i in I)
        for i in I:
            if x[i]:continue
            assert line(M,x,i)+q[i]*M[x]==d[i]
            assert line(L[i],x,i)+q[i]*L[i][x]==1
    assert all((density((0,0,0))[i]-line(M,(0,0,0),i))/q[i]==M[0,0,0] for i in I)
    return len(cells),sum(sum(density(x))<3*half for x in cells)


def obstruction():
    P=[[Q(2,3),Q(1,6),Q(1,6)]]*3
    D=[[Q(3,4)]*3]*3
    def entry(i,a,b):
        if i==2:return Q(int(a!=b))
        return Q(b if i==0 else a,2)
    r=make(P,entry,D)
    for k in [1,2]:
        x=(1,1,k)
        ds=[r[i][x[i-2],x[i-1]] for i in I]
        assert ds==[Q(k,2),Q(k,2),Q(0)]
        assert (max(0,sum(ds)-3*half),min(ds)-half)==(Q(k-1,2),-half)
    print('empty pair: parameter constraints (0,-1/2) and (1/2,-1/2) PASS')

def run():
    obstruction()
    for n in (8,18):
        P=[[Q(2,3),Q(1,3)]]*3 if n==8 else [[Q(2,3),Q(1,6),Q(1,6)]]*2+[[Q(2,3),Q(1,3)]]
        core=[{(a,b): Q(1,8) if n==18 and i==2 and a==b else Q(1) for a in range(1,len(P[i-2]))
               for b in range(1,len(P[i-1]))} for i in I]
        for c,d0 in product([Q(3,8),Q(9,7)],[Q(0),Q(3,5)]):
            alpha=(9*c+5*d0)/14
            beta=15*(c-d0)/14
            assert alpha+beta/3==c and alpha-3*beta/5==d0
            result=test(P,core,c,d0)
            assert result==(n,0 if n==8 else 2)
            print('cells',n,'c,d',c,d0,'alpha,beta',alpha,beta,'PASS')
if __name__=='__main__':run()
