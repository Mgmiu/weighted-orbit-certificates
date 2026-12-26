"""Run with python -B verify.py. Python 3.9+, no external dependencies."""
from fractions import Fraction as Q
from pathlib import Path
from hashlib import sha256
import cross
import rectangle
import relaxed
import single_instance
import blocks
import theta_cases
import theta_bounds
import unequal_bounds
import arrays
import certificates
import positive_arrays
import positive_bounds

def sharpness():
    D=lambda t:1-t-t*t-3*t**3-4*t**4
    C=lambda t:Q(4,3)*t*t*(1+t+2*t*t)
    cubic=lambda p:1-5*p+8*p*p-8*p**3
    # Four distinct samples prove the degree-at-most-three identity.
    # The quartic identity (1-p)^4 D(p/(1-p))=cubic(p) uses five.
    for p in [Q(0),Q(1,10),Q(1,5),Q(1,4),Q(3,10)]:
        k=(1-3*p)/(4*(1-2*p)*(1-p))
        assert 4*(1-2*p)*(1-p)*(Q(1,2)+p-2*k*p-Q(3,4))==-cubic(p)
        assert (1-p)**4*D(p/(1-p))==cubic(p)
    lo,hi=Q(3,10),Q(151,500)
    for _ in range(70):
        p=(hi+lo)/2
        if D(p/(1-p))>0: lo=p
        else: hi=p
    assert D(lo/(1-lo))>0>D(hi/(1-hi))
    print('theta_zero between',1-hi,'and',1-lo)
    print('decimal approximation',float(1-lo))
    for j in range(1,501):
        t=Q(j,1000)
        mu=max(Q(0),-D(t)/C(t))
        assert 0<=mu<=Q(3,2)
        assert D(t)+C(t)*mu>=0
        assert 2*(2-t+t*t)*((1+t)*(1-2*t)+Q(4,3)*t*t*mu)-(1-t)*(3-2*t-5*t*t+4*t*t*mu)==D(t)+C(t)*mu
        if mu==0: continue
        c=2*mu/3
        a=1+t-t*c
        b=(1+t-4*t*mu/3)/(1-t)
        d=1+t-t*b
        h=2*d
        f=1+t-t*h
        u=(3-t)/4
        v=(3+t*t)/4
        m=1+t-t*mu
        n=(1+t)*u-t*m
        l=(1+t)*v-t*n
        assert min(a,b,c,d,h,f,mu,m,n,l)>=0 and a<=2*b
        assert m==a/2+2*b*(u-Q(1,2))
        assert n==2*d*(u-Q(1,2))+h*(v-Q(1,2))
        assert l==3*f*(v-Q(1,2))
    assert (mu,m,n,l)==(Q(9,16),Q(39,32),Q(21,64),Q(135,128))
    print('p=1/3 minimal masses',mu,m,n,l)

if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable assertions')
    root=Path(__file__).resolve().parent
    manifest=root/'SHA256SUMS.txt'
    if not manifest.is_file(): raise FileNotFoundError(manifest)
    if manifest.exists():
        for line in manifest.read_text(encoding='ascii').splitlines():
            digest,filename=line.split('  ',1)
            assert sha256((root/filename).read_bytes()).hexdigest()==digest,filename
        print('Manifest verified.')
    certificates.check()
    positive_bounds.check()
    sharpness()
    arrays.example()
    assert arrays.run(True)==(2117,143821,1787,55,2117)
    assert arrays.run(False)==(2750,179961,2105,41,2750)
    assert positive_arrays.run()==(701,27334,76)
    rectangle.run()
    single_instance.check()
    relaxed.run()
    assert cross.run()==[498,13081,497,200,232]
    blocks.run()
    theta_bounds.run()
    unequal_bounds.run()
    theta_cases.grid()
    theta_cases.unequal()
    print('PASS')
