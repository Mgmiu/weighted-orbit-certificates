"""Exact certificate for a graph with 3 x 384 vertices. No LP solver."""
from itertools import product
from fractions import Fraction as Q
from math import gcd

labels='SBC'
sizes=dict(zip(labels,(16,112,256)))
wt={k:Q(n,384) for k,n in sizes.items()}
r={'SS':Q(0),'SB':Q(1),'SC':Q(11,16),'BB':Q(1),'BC':Q(5,8),'CC':Q(207,256)}
def canon(x):
    return ''.join(sorted(x,key=labels.index))
def pair(x,i):
    return canon(x[:i]+x[i+1:])
def row(m,**coeff):
    return Q(m),{k:Q(v) for k,v in coeff.items()}
table={
    'SSS':row(0,SS=0),
    'SSB':row(0,SS=0,SB=0),
    'SBB':row(0,SB=0,BB=0),
    'BBB':row('9/7',BB='6/7'),
    'SSC':row(0,SS='3/2',SC=2),
    'SBC':row('3/2',SB='3/2',SC=2,BC=3),
    'BBC':row('15/16',BB='9/8',BC='3/2'),
    'SCC':row('3/8',SC='1/2',CC='48/79'),
    'BCC':row('111/256',BC='21/32',CC='69/79'),
    'CCC':row('4095/4096',CC='1365/1264')
}
def check():
    assert __debug__
    # One pair of parts suffices since all three are identical copies.
    assert sum(sizes.values())==384
    for a in labels:
        degree=[0]*sizes[a]
        for b in labels:
            m=gcd(sizes[a],sizes[b])
            density=r[canon(a+b)]
            cutoff=density*m
            assert cutoff.denominator==1
            cols=[0]*sizes[b]
            for i in range(sizes[a]):
                for j in range(sizes[b]):
                    hit=(j-i)%m<cutoff.numerator
                    assert hit==(((j+1)%sizes[b]-(i+1)%sizes[a])%m<cutoff.numerator)
                    degree[i]+=hit
                    cols[j]+=hit
            assert all(c==sizes[a]*density for c in cols)
        assert set(degree)=={288}
    for x in product(labels,repeat=3):
        lam,L=table[canon(x)]
        l=[L[pair(x,i)] for i in range(3)]
        assert lam>=0 and min(l)>=0 and 2*max(l)<=sum(l)
        assert lam==sum(l[i]*(r[pair(x,i)]-Q(1,2)) for i in range(3))
        for i in range(3):
            if x[i]!='C':continue
            k=pair(x,i)
            lines=[(wt[t],*table[canon(x[:i]+(t,)+x[i+1:])]) for t in labels]
            assert sum(p*w for p,w,_ in lines)==r[k]
            assert sum(p*coef[k] for p,_,coef in lines)==1
    for x,expected in [('SSS',(0,-Q(1,2))),('SSB',(Q(1,2),-Q(1,2)))]:
        h=[r[pair(x,i)]-Q(1,2) for i in range(3)]
        assert (max(0,sum(h)),min(h))==expected
    # W=7*mu+nu. Evaluate both affine functions at 0 and 1.
    t,b,q=(wt[k] for k in labels)
    for W in (0,1):
        m1=(1-t*W)/q
        z=4*(m1-1/(2*q))
        d=(1-b*z)/q
        m2=(r['BC']-t/q-b*m1)/q
        K=2*(r['BC']+r['CC']-1)
        assert m1==Q(3,2)-Q(W,16) and z==3-Q(W,4)
        assert d==Q(3,16)+Q(7*W,64) and K==Q(111,128)
        assert m2==Q(3,16)+Q(7*W,256)
        assert (K*d-m2)*8192==553*W-204
    assert 7*table['BBB'][0]+table['SBB'][0]>=Q(204,553)
    print('single graph: degree 288/384, 27 cells, 27 lines, W >= 204/553 PASS')
if __name__=='__main__':check()
