"""Cell-by-cell tests of the positive construction. Exact arithmetic only."""
from fractions import Fraction as Q
from random import Random
from itertools import product
from arrays import make
I=range(3)
alpha=Q(3,8)
half=Q(1,2)

def test(P,core):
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
            M[x]=alpha*(sum(d)-3*half)
            for l in L:l[x]=alpha
            continue
        i=zeros[0]
        M[x]=(d[i]-line(M,x,i))/q[i]
        for k in zeros:L[k][x]=(1-line(L[k],x,k))/q[k]
        if len(zeros)==1:
            j,k=i-2,i-1
            b=alpha+(1-alpha)/(2*q[i]*(d[j]+d[k]-1))
            L[j][x]=L[k][x]=b
        if len(zeros)==2:
            i=3-sum(zeros)
            L[i][x]=(M[x]-sum(L[k][x]*(d[k]-half) for k in zeros))/(d[i]-half)
            assert L[i][x]<=Q(3,2)
    for x in cells:
        d=density(x)
        y=[l[x] for l in L]
        assert M[x]>=0 and min(y)>=0 and max(y)*2<=sum(y)
        assert M[x]==sum(y[i]*(d[i]-half) for i in I)
        for i in I:
            if x[i]:continue
            assert line(M,x,i)+q[i]*M[x]==d[i]
            assert line(L[i],x,i)+q[i]*L[i][x]==1
    # 0 denotes the large orbit. Recompute CCC three ways from the other cells.
    ccc=(0,0,0)
    for i in I:
        assert (density(ccc)[i]-line(M,ccc,i))/q[i]==M[ccc]
        assert (1-line(L[i],ccc,i))/q[i]==L[i][ccc]
    return len(cells),sum(sum(density(x))<3*half for x in cells)

def feasible(P,core):
    for i in I:
        a,b=P[i-2],P[i-1]
        for j in range(1,len(a)):
            if sum(b[k]*(1-core[i][j,k]) for k in range(1,len(b)))>Q(1,4):return False
        for k in range(1,len(b)):
            if sum(a[j]*(1-core[i][j,k]) for j in range(1,len(a)))>Q(1,4):return False
    return True

def run():
    rng=Random(3173)
    count=cells=hard=0
    for j in range(900):
        P=[]
        for i in I:
            k=rng.randint(1,4)
            a=20 if j%3==0 else rng.randint(k,20)
            ends=[0]+sorted(rng.sample(range(1,a),k-1))+[a]
            P.append([1-Q(a,60)]+[Q(v-u,60) for u,v in zip(ends,ends[1:])])
        # At most one of the three matrices can dip below 1/2 in the
        # first two groups. The third group has independent matrices.
        lo=(1,8,8) if j%3==0 else ((1,5,6) if j%3==1 else (3,3,3))
        core=[{(a,b):Q(rng.randint(lo[i],8),8) for a in range(1,len(P[i-2]))
               for b in range(1,len(P[i-1]))} for i in I]
        if any(sum(core[i][x[i-2],x[i-1]] for i in I)<Q(3,2)
               for x in product(*(range(1,len(p)) for p in P))):continue
        if not feasible(P,core):continue
        n,h=test(P,core)
        count+=1;cells+=n;hard+=int(h>0)
    print('positive arrays / cells / negative unit capacities:',count,cells,hard)
    # The first two parts have two small orbits. All large labels have mass 2/3.
    P=[[Q(2,3),Q(1,6),Q(1,6)]]*2+[[Q(2,3),Q(1,3)]]
    core=[{(a,b): Q(1) if i!=2 or a!=b else Q(1,8) for a in range(1,len(P[i-2]))
               for b in range(1,len(P[i-1]))} for i in I]
    print('specific example:',test(P,core))
    assert test(P,core)==(18,2)
    # Zero small mass is allowed.
    for p in product((Q(0),Q(1,3)),repeat=3):
        P=[[1-x,x] if x else [Q(1)] for x in p]
        for d in product((Q(1,8),Q(1,2),Q(1)),repeat=3):
            core=[{(1,1):v} for v in d]
            if sum(d)>=3*half and feasible(P,core):test(P,core)
    print('boundary checks passed')
    return count,cells,hard

if __name__=='__main__':run()
