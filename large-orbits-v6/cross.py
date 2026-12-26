"""Conditional two-thirds theorem. The graph data in this test are density arrays."""
from arrays import make, test
from fractions import Fraction as Q
from itertools import product
from random import Random
I=range(3)
def check(P,r,D):
    assert all(p[0]>=Q(2,3) for p in P)
    for i in I:
        for (x,y),d in r[i].items():
            if (x==0)!=(y==0):assert d>=Q(3,4)
            for k,a,b in [(0,x,y),(1,y,x)]:
                p=P[i-1-k]
                row=sum(p[t]*r[i][(a,t) if k==0 else (t,a)] for t in range(len(p)))
                assert row==D[i-2+k][a]>=Q(3,4)
    return test(P,r,D,False)

def run():
    P=[[Q(2,3),Q(1,6),Q(1,6)]]*3
    D=[[Q(3,4),Q(3,4),Q(5,6)]]*3
    r=make(P,lambda i,a,b:Q(0) if a==b==1 else Q(1,2),D)
    print('sparse 27-cell example',check(P,r,D))
    assert r[0][0,0]==Q(5,8)
    rng=Random(29421)
    counts=[0]*5
    for n in range(1800):
        P=[]
        for i in I:
            k=rng.randint(1,3)
            total=12 if n%2 else rng.randint(max(7,k),12)
            ends=[0]+sorted(rng.sample(range(1,total),k-1))+[total]
            P.append([1-Q(total,36)]+[Q(b-a,36) for a,b in zip(ends,ends[1:])])
        core=[{(j,k):Q(rng.randint(0,8),8)
               for j in range(1,len(P[i-2])) for k in range(1,len(P[i-1]))} for i in I]
        D=[[None] for i in I]
        for i in I:
            for a in range(1,len(P[i])):
                x=sum(P[i-2][j]*core[i-1][a,j] for j in range(1,len(P[i-2])))
                y=sum(P[i-1][j]*core[i-2][j,a] for j in range(1,len(P[i-1])))
                low=max(Q(3,4),x+Q(3,4)*P[i-2][0],y+Q(3,4)*P[i-1][0])
                high=min(x+P[i-2][0],y+P[i-1][0])
                if low>high:break
                D[i].append(low+(high-low)*rng.choice([Q(0),Q(1,2),Q(1)]))
        if any(len(D[i])!=len(P[i]) for i in I):continue
        q=[p[0] for p in P]
        s=[sum(a*b for a,b in zip(P[i][1:],D[i][1:])) for i in I]
        lo=max(s[i]+Q(3,4)*q[i] for i in I)
        hi=min([s[i]+q[i] for i in I]+[s[i-2]+s[i-1]+q[i-2]*q[i-1]-
            sum(P[i-2][a]*P[i-1][b]*c for (a,b),c in core[i].items()) for i in I])
        if lo>hi:continue
        rho=lo+(hi-lo)*rng.choice([Q(0),Q(1,2),Q(1)])
        for i in I:D[i][0]=(rho-s[i])/q[i]
        r=make(P,lambda i,a,b:core[i][a,b],D)
        bad,cells=check(P,r,D)
        nr=len(set(sum(D,[])))>1
        for j,v in enumerate((1,cells,nr,min(q)==Q(2,3) and nr,any(0 in m.values() for m in core))):
            counts[j]+=v
    print('cross: arrays, cells, nonregular, boundary nonregular, with an empty small pair',counts)
    return counts
if __name__=='__main__': run()
