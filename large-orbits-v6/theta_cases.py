"""Independent recurrence for matched and unmatched profiles, using exact fractions."""
from fractions import Fraction as Q
from itertools import product
from arrays import make
from blocks import partition
I=range(3)
K=(Q(3,8),Q(9,7))
H=Q(1,2)

def check(profiles,theta,k,dense=None,tilt=None):
    # label 0 is C, 1 is the optional free block B (zero size allowed),
    # labels 2,3,... are the special blocks S_i. Each list is in core units.
    dense=theta>=H if dense is None else dense
    assert (dense and theta>=H) or (not dense and theta<=H)
    g=[1+sum(row) for row in profiles]
    P=[ [1/g[i]]+[v/g[i] for v in profiles[i]] for i in I ]
    assert min(row[0] for row in P)>=Q(2,3)
    D=[[Q(3,4)]*len(p) for p in P]
    def diag(a,b):return a==b and a>=2
    r=make(P,lambda i,a,b:theta if diag(a,b) else Q(1),D)
    labs=[[j for j,p in enumerate(row) if p] for row in P]
    cells=list(product(*labs))
    def at(v,i):return r[i][v[i-2],v[i-1]]
    def rep(v,i,j):return v[:i]+(j,)+v[i+1:]
    def line(v,i,t):
        return sum(P[i][j]*t[rep(v,i,j)] for j in labs[i] if j)
    L=[{} for i in I];W={}
    for v in sorted(cells,key=lambda x:x.count(0)):
        zeros=[i for i in I if v[i]==0]
        h=[at(v,i)-H for i in I]
        if not zeros:
            W[v]=3*k*max(0,min(h))
            repeats=sum(diag(v[i-2],v[i-1]) for i in I)
            ell=k if not repeats or (dense and repeats==3) else (W[v]/sum(h) if dense else Q(0))
            for j in I:L[j][v]=ell
            continue
        i=zeros[0]
        W[v]=g[i]*(at(v,i)-line(v,i,W))
        for j in zeros:L[j][v]=g[j]*(1-line(v,j,L[j]))
        if len(zeros)==1:
            j,l=(i+1)%3,(i+2)%3
            x=profiles[i][v[j]-1] if v[j]>1 else Q(0)
            u=profiles[i][v[l]-1] if v[l]>1 else Q(0)
            diff=(max(0,2-4*theta) if tilt is None else tilt)*(u-x)
            # L_l is for (v_j,C_i). Solve capacity and the prescribed difference.
            L[j][v]=(W[v]-L[i][v]*h[i]-diff*h[l])/(h[j]+h[l])
            L[l][v]=L[j][v]+diff
        if len(zeros)==2:
            j=3-sum(zeros)
            L[j][v]=(W[v]-sum(h[i]*L[i][v] for i in zeros))/h[j]
    for v in cells:
        vals=[l[v] for l in L]
        assert W[v]>=0 and min(vals)>=0 and 2*max(vals)<=sum(vals),(v,W[v],vals)
        assert W[v]==sum((at(v,i)-H)*vals[i] for i in I)
        for i in I:
            if v[i]:continue
            assert P[i][0]*W[v]+line(v,i,W)==at(v,i)
            assert P[i][0]*L[i][v]+line(v,i,L[i])==1
    return len(cells)

def grid():
    count=cells=0
    for w in range(5):
        for f in range(w+1):
            for p in partition(w-f,w):
                row=[Q(t,8) for t in (f,)+p]
                for a in range(9):
                    theta=Q(a,8)
                    if any((1-theta)*t>(1+sum(row))/4 for t in row[1:]):continue
                    for dense in ([False,True] if a==4 else [a>4]):
                        for k in K:
                            cells+=check([row]*3,theta,k,dense)
                            count+=1
    print('theta grid: endpoint/branch cases and cells',count,cells)
    assert (count,cells)==(514,18052)
def unequal():
    from random import Random
    rng=Random(60923)
    cells=cases=0
    for _ in range(100):
        m=rng.randint(1,4)
        rows=[]
        for i in I:
            w=rng.randint(0,12)
            use=w
            parts=[]
            for _label in range(m):
                v=rng.randint(0,min(w//2,use))
                parts.append(v)
                use-=v
            rng.shuffle(parts)
            rows.append([Q(a,24) for a in [use]+parts])
        theta=Q(rng.randint(0,8),8)
        for k in (H,Q(9,7)):
            cells+=check(rows,theta,k)
            cases+=1
    assert (cases,cells)==(200,6874)
    print('unequal endpoint cases, cells',cases,cells)
    # A failed extension only for THIS coefficient prescription.
    rows=[[Q(1,4),Q(1,4)],[H,Q(0)],[Q(1,4),Q(1,4)]]
    try:check(rows,H,Q(3,8),dense=False)
    except AssertionError as exc:
        assert exc.args==(((0,0,2),Q(57,128),[Q(3,16),Q(5,8),Q(17,20)]),)
        assert Q(17,20)-Q(3,16)-Q(5,8)==Q(3,80)
        print('unequal: specific coefficient prescription fails at c=9/8 by 3/80 (expected)')
    else:raise AssertionError('expected the lower endpoint to fail for this prescription')
if __name__=='__main__':grid();unequal()
