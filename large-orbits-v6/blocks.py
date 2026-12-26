"""Exact calculation for the block family. Run with python -B blocks.py."""
from itertools import product
from rectangle import test as rectangle_test
from fractions import Fraction as Q
from positive_bounds import U,V,M,X,Y
from math import comb
def polys(x,y,z,T,k):
    w=x+y
    g=T+w
    h=(T-w)/4
    R=(T*T+w*w)/4-x*x-y*z
    Z=4*(h+x)
    m=g*(3*T/4-5*w/4+2*x)+y*(y-z)*3*k/2
    for tag,v in [('J',z),('C',0)]:
        den=2*h+x+v
        top=g/2-(y-v)*k
        # d = P / (T Z den)
        P=(g*Z-x*g)*den-Z*(y*top if tag=='J' else ((y-z)*top+z*den))
        yield tag+'lower',m*Z*den-2*(h+x)*P
        yield tag+'upper',2*(R+T*(h+x))*P-T*m*Z*den
def bern():
    total=zeros=0
    T=U+V+M
    L=X+Y
    for k in [Q(3,8),Q(9,7)]:
        for n,(x,y) in enumerate([(V/3+3*M/8,M/8),(3*V/8+M/8,V/8+3*M/8),(V/8,3*V/8+M/3),(V/8,U/3+3*V/8+M/2)]):
            z=y if n<3 else (T+x)/3
            for name,P in polys(x*L,y*L,z*X,T*L,k):
                deg=max(map(sum,P))//2
                assert all(sum(e[:2])==sum(e[2:])==deg for e in P)
                assert deg==(4 if name.endswith('lower') else 5)
                assert min(P.values())>0
                count=comb(deg+2,2)*(deg+1)
                total+=count
                zeros+=count-len(P)
                if len(P)<count:
                    assert k==Q(3,8) and n==3 and name.endswith('upper')
                    assert (0,5,0,0,5) not in P
    assert (total,zeros)==(3216,2)
    print('blocks: homogeneous coefficients total, positive, zero',total,total-zeros,zeros)
def check_case(parts,free,k):
    # parts are the deleted diagonal block masses divided by the core mass.
    # free is the optional universal small block mass in the same units.
    assert all(x>0 for x in parts) and free>=0
    w=sum(parts,free);g=1+w
    assert 0<w<=Q(1,2) and all(4*x<=g for x in parts)
    masses=[Q(1)]+list(parts)+([free] if free else [])
    X=[Q(0)]+list(parts)+([Q(0)] if free else [])
    labels=range(len(masses))
    h=(1-w)/4
    R=(1+w*w)/4-sum(v*v for v in parts)
    def edge(i,j):
        if i==j==0:return Q(1,2)+R
        if not i or not j:return Q(1,2)+h+X[i+j]
        return Q(0 if i==j and X[i] else 1)
    for i in labels:
        assert sum(masses[j]*edge(i,j) for j in labels)==3*g/4
        assert all(0<=edge(i,j)<=1 for j in labels)
    cells=list(product(labels,repeat=3))
    W={}; L={}
    def density(v,i):return edge(v[i-2],v[i-1])
    def replace(v,i,s):return v[:i]+(s,)+v[i+1:]
    def rest(v,i,table):
        return sum(masses[s]*table[replace(v,i,s)] for s in labels if s)
    for v in sorted(cells,key=lambda v:v.count(0)):
        z=[i for i,t in enumerate(v) if t==0]
        r=[density(v,i) for i in range(3)]
        if not z:
            W[v]=3*k*max(0,min(r)-Q(1,2))
            L[v]=[k if min(r) else Q(0)]*3
            continue
        i=z[0]
        W[v]=g*r[i]-rest(v,i,W)
        L[v]=[None]*3
        for j in z:
            L[v][j]=g-sum(masses[s]*L[replace(v,j,s)][j] for s in labels if s)
        if len(z)==1:
            a,b=v[i-2],v[i-1]
            v0=X[a]+X[b]
            p=(g/2-(w-v0)*k)/(2*h+v0) if r[i] else g/(4*(h+X[a]))
            L[v][i-2]=L[v][i-1]=p
        if len(z)==2:
            i=3-sum(z)
            x=X[v[i]]
            y=w-x
            m=g*(Q(3,4)-5*w/4+2*x)+3*k*(y*y-sum(a*a for a in parts)+x*x)/2
            assert m==W[v] and L[v][z[0]]==L[v][z[1]]
            L[v][i]=(m-2*(h+x)*L[v][z[0]])/R
    for v in cells:
        assert W[v]>=0 and min(L[v])>=0 and 2*max(L[v])<=sum(L[v])
        assert W[v]==sum(L[v][i]*(density(v,i)-Q(1,2)) for i in range(3))
        for i in range(3):
            if v[i]:continue
            assert sum(masses[s]*W[replace(v,i,s)] for s in labels)==g*density(v,i)
            assert sum(masses[s]*L[replace(v,i,s)][i] for s in labels)==g
    return len(cells)

def partition(n,largest):
    if not n:yield ()
    for j in range(1,min(largest,n)+1):
        for tail in partition(n-j,j):
            yield (j,)+tail

def run():
    if not __debug__:raise RuntimeError('Enable assertions')
    bern()
    for k in [Q(3,8),Q(9,7)]:
        assert check_case([],Q(1,2),k)==8
        assert check_case([Q(1,16)],Q(7,16),k)==27
        P=[[Q(2,3),Q(1,6),Q(1,6)]]*2+[[Q(2,3),Q(1,3)]]
        core=[{(a,b): Q(1,8) if i==2 and a==b else Q(1)
            for a in range(1,len(P[i-2])) for b in range(1,len(P[i-1]))} for i in range(3)]
        assert rectangle_test(P,core,k,Q(0))==(18,2)
        print('8, 18, 27 cells, pure minimum coefficient',3*k,'PASS')
    n=nc=0
    for w in range(1,9):
        for f in range(w+1):
            for parts in partition(w-f,(16+w)//4):
                for k in [Q(3,8),Q(9,7)]:
                    nc+=check_case([Q(a,16) for a in parts],Q(f,16),k)
                n+=1
    assert (n,nc)==(179,42672)
    print('blocks: grid inputs, cell checks at both endpoints',n,nc)
if __name__=='__main__':run()
