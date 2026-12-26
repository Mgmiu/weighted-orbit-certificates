from fractions import Fraction as Q
from itertools import product
from random import Random
R=Random(314159)
I=range(3)
def make(P,entries,D):
 def matrix(i):
  j,k=(i+1)%3,(i+2)%3
  m={(x,y):entries(i,x,y) for x in range(1,len(P[j])) for y in range(1,len(P[k]))}
  for x in range(1,len(P[j])):
   m[x,0]=(D[j][x]-sum(P[k][y]*m[x,y] for y in range(1,len(P[k]))))/P[k][0]
  for y in range(len(P[k])):
   m[0,y]=(D[k][y]-sum(P[j][x]*m[x,y] for x in range(1,len(P[j]))))/P[j][0]
  assert all(0<=v<=1 for v in m.values())
  assert sum(P[k][y]*m[0,y] for y in range(len(P[k])))==D[j][0]
  return m
 return [matrix(i) for i in I]
def test(P,r,D,old):
 q=[p[0] for p in P]
 def ds(z):return [r[i][z[i-2],z[i-1]] for i in I]
 def shift(z,i,t):
  w=list(z);w[i]=t;return tuple(w)
 def av(tab,z,i):
  return sum(P[i][a]*tab[shift(z,i,a)] for a in range(1,len(P[i])))
 C=list(product(*[range(len(p)) for p in P]))
 M={};L=[{} for i in I]
 for z in sorted(C,key=lambda t:t.count(0)):
  Z=[i for i in I if z[i]==0]
  d=ds(z)
  if not Z:
   M[z]=0
   for l in L:l[z]=0
   continue
  M[z]=(d[Z[0]]-av(M,z,Z[0]))/q[Z[0]]
  for i in Z:L[i][z]=(1-av(L[i],z,i))/q[i]
  if len(Z)==1:
   i=Z[0];j,k=i-2,i-1
   L[j][z]=L[k][z]=Q(1,2)/(q[i]*(d[j]+d[k]-1))
  if len(Z)==2:
   j,k=Z;i=3-j-k
   L[i][z]=(M[z]-sum(L[l][z]*(d[l]-Q(1,2)) for l in Z))/(d[i]-Q(1,2))
   L[i][z]=max(L[i][z],abs(L[j][z]-L[k][z]))
   assert 0<=L[i][z]<=1/min(q[j],q[k])
   sl=q[j]*q[k]*(sum(L[l][z]*(d[l]-Q(1,2)) for l in I)-M[z])
   r0=Q(1,4)+(1-q[j])*(1-q[k])/(4*q[j]*q[k])
   eps=sum(P[j][s]*D[j][s] for s in range(len(P[j])))-Q(3,4)
   eta=[sum(P[l][s]*(D[l][s]-Q(3,4)) for s in range(1,len(P[l]))) for l in I]
   # Orient beta >= alpha before picking the excess of part k.
   if L[j][z]<L[k][z]:j,k=k,j
   assert 0<=sl<=2*(D[i][z[i]]-Q(3,4))/3+eps-eta[k]
   if old:
    assert sl<=2*(D[i][z[i]]-Q(3,4))/3+max(q[j],q[k])*max(0,d[i]-Q(1,2)-r0)
 for z in C:
  d=ds(z);y=[l[z] for l in L]
  assert min(y)>=0 and 2*max(y)<=sum(y)
  assert M[z]>=0 and M[z]<=sum(y[i]*(d[i]-Q(1,2)) for i in I)
  for i in I:
   if z[i]!=0: continue
   assert q[i]*M[z]+av(M,z,i)==d[i]
   assert q[i]*L[i][z]+av(L[i],z,i)==1
 return sum(sum(ds(z))<Q(3,2) for z in C),len(C)
def run(old):
 R.seed(314159)
 a=b=c=d=w=0
 for _ in range(3000):
  P=[]
  for i in I:
   parts=R.randrange(1,6)
   m=sorted(R.sample(range(1,25),parts-1)+[28])+[0]
   P.append([1-Q(sum(m[j]-m[j-1] for j in range(parts)),100)]+[Q(m[j]-m[j-1],100) for j in range(parts)])
   if _%2==1:
    P[i][-1]/=2;P[i][0]+=P[i][-1]
  if not old:
   for row in P:
    delta=Q(30169,100000)-Q(7,25)
    row[0]-=delta;row[-1]+=delta
  core=[{(x,y): (Q(R.randrange(1,9),8) if old else Q(R.randrange(2,11),10)) for x in range(1,len(P[i-2])) for y in range(1,len(P[i-1]))} for i in I]
  D=[[0] for i in I]
  for i in I:
   for x in range(1,len(P[i])):
    mx=min(P[i-2][0]+sum(P[i-2][y]*core[i-1][x,y] for y in range(1,len(P[i-2]))),P[i-1][0]+sum(P[i-1][y]*core[i-2][y,x] for y in range(1,len(P[i-1]))))
    D[i].append(Q(3,4)+(mx-Q(3,4))*R.choice([Q(0),Q(1),Q(1),Q(1,2)]))
  s=[sum(x*y for x,y in zip(P[i],D[i])) for i in I]
  mn=max(s[i]+P[i][0]*Q(3,4) for i in I)
  mx=min([s[i]+P[i][0] for i in I]+[s[i-2]+s[i-1]+P[i-2][0]*P[i-1][0]-sum(P[i-2][x]*P[i-1][y]*f for (x,y),f in core[i].items()) for i in I])
  if mx<mn:continue
  rho=mn+(mx-mn)*R.choice([Q(0),Q(0),Q(1,2),Q(1)])
  for i in I:D[i][0]=(rho-s[i])/P[i][0]
  if min(p[0] for p in P)>=Q(3,4):continue
  r=make(P,lambda i,x,y:core[i][x,y],D)
  n,g=test(P,r,D,old);w+=int(len(set(sum(D,[])))>1);a+=1;b+=g;c+=int(n>=2);d=max(d,n)
 print('all / cells / multiple negatives / max / nonregular',a,b,c,d,w,flush=True)
 return a,b,c,d,w

def example():
 P=[[Q(3,4),Q(1,6),Q(1,12)]]*3
 D=[[Q(3,4),Q(3,4),Q(5,6)]]*3
 r=make(P,lambda i,x,y:Q(x==y==2),D)
 assert test(P,r,D,True)==(7,27)
 from collections import Counter
 counts=Counter((z.count(0),sum(r[i][z[i-2],z[i-1]] for i in I)-Q(3,2)) for z in product(I,repeat=3))
 print('9/2/1 diagnostic by number of large labels and B0:',sorted(counts.items()))
