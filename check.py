"""Exact checks for the variance bound. No third-party dependencies."""
from fractions import Fraction as F
from itertools import product


def certify_numbers():
    v=F(1,101)
    assert (1-v)*F(197,200)**2-v>F(19,20)
    assert F(13,9)*F(20,19)<F(8,5)
    assert F(13,9)+F(8,5)*v<F(3,2)
    assert 3*v/(1-2*v)<F(1,16)
    assert F(9,256)*F(197,200)**2>F(17,500)
    assert F(17,500)-F(33,20)*v>=F(7,400)
    assert F(9,16)+v*F(13,16)<F(23,40)
    assert F(117,256)+v*F(13,16)<F(467,1000)
    assert F(467,1000)+F(3,4)*(1+F(23,40))<F(33,20)
    assert (F(3,2)*F(23,40)+F(1,2))*F(13,9)+F(3,8)*F(3,2)+F(3,2)<F(41,10)
    assert F(41,10)**2/(4*F(7,400))==F(1681,7)
    assert F(169,144)*F(256,117)<3
    assert (F(1681,7)+F(169,256)*F(13,9)**2)*F(256,117)<540
    t=F(13,16)
    for n in range(3,204,2):
        v=F(1,n); q=(1+3*v)/4
        assert t*t+3*q/4+q*q/4-2*q*t+(2*t-q)*v==F(117,256)+F(13,16)*v-F(39,64)*v*v
        assert (1-2*v)*(1-v-t)**2+t*t*v==F(9,256)+F(55,256)*v+F(7,4)*v*v-2*v**3
    for n in (101,201,501,1001):
        m=(n-1)//2
        lo={101:13373,201:13355,501:13343,1001:13338}[n]
        x=2*(1-F(lo,10000*n))
        def xiang(t):
            return ((12*m**3-8*m*m)*t**3-(18*m**4+33*m**3-30*m*m)*t*t
                    +(36*m**4+12*m**3-3*m*m-18*m+2)*t-(36*m**3-30*m*m))
        assert xiang(x)>0>xiang(x+F(2,10000*n))
        b=F(13,9)-F(3,n)-F(540,n*n)
        print(n,'general lower bound for n*c times 10000, rounded down:',int(b*10000))
    for n,t in [(23,F(8934,10000)),(25,F(885,1000)),(31,F(8677,10000))]:
        v=F(1,n); q=(1+3*v)/4
        u=t*t+3*q/4+q*q/4-2*q*t+(2*t-q)*v
        p=(1-t)**2+(2*t-1)*v
        f=lambda c:u*c-p*c*c-t*t*v*(1-c*c)
        assert 2*t+v>=1+q/4
        cap=2**(n-2)
        a,b=0,cap
        while b-a>1:
            k=(a+b)//2
            if f(1-F(k,cap))<0:b=k
            else:a=k
        assert f(1-F(a,cap))>=0>f(1-F(b,cap))
        assert u-2*max(0,p-t*t*v)*(1-F(b,cap))>0
        print(n,'pure upper bound',a)

# Independent five-qubit tests. Real sparse matrices with exact rational entries.
N=32
I={(i,i):F(1) for i in range(N)}
def add(*args):
    ans={}
    for A in args:
        for ij,c in A.items():ans[ij]=ans.get(ij,0)+c
    return {ij:c for ij,c in ans.items() if c}
def mul(A,B):
    rows=[[] for i in range(N)]
    for (i,j),c in B.items():rows[i].append((j,c))
    ans={}
    for (i,j),c in A.items():
        for k,d in rows[j]:ans[i,k]=ans.get((i,k),0)+c*d
    return {ij:c for ij,c in ans.items() if c}
def sc(c,A):
    return {ij:c*v for ij,v in A.items() if c*v}
def sub(A,B):return add(A,sc(-1,B))
def prodtrace(A,B):
    return sum((v*B.get((j,i),0) for (i,j),v in A.items()),F(0))/N
def avg(seq):
    seq=list(seq)
    return sc(F(1,len(seq)),add(*seq))
def twirl(A,i):
    out={}
    for (x,y),v in A.items():
        if (x^y)&(1<<i):continue
        v=(v+A.get((x^(1<<i),y^(1<<i)),0))/2
        if v:out[x,y]=out[x^(1<<i),y^(1<<i)]=v
    return out
def proj(v):
    return {(i,j):F(x*y,sum(z*z for z in v.values())) for i,x in v.items() for j,y in v.items()}
def parity(x):return x.bit_count()&1
def graph():
    words=[0]+[int(('11010'*2)[i:i+5],2) for i in range(5)]
    rot=lambda k:((k<<1)&31)|(k>>4)
    return add(*(proj({x:(-1)**(parity(x&w)^parity(x&rot(x))) for x in range(N)}) for w in words))
def tilted():
    return add(*(proj({a:2,15-a:2,16+b:1,31-b:1}) for a,b in ((0,3),(5,6))))
def test(P,K):
    assert mul(P,P)==P and prodtrace(I,P)*N==K
    sums=[F(0)]*6
    for x,zmask in product(range(N),repeat=2):
        S={(j^x,j):(-1)**parity(j&zmask) for j in range(N)}
        w=(x|zmask).bit_count()
        a=prodtrace(P,S)
        sums[5-w]+=16*a*a
        if w==1:assert mul(P,mul(S,P))==sc(a*N/K,P)
    Ds=[sub(I,sc(4,twirl(P,i))) for i in range(5)]
    R=avg(Ds);X=[twirl(R,i) for i in range(5)]
    for i,D in enumerate(Ds):
        assert X[i]==avg(twirl(D,j) for j in range(5))
        for j in range(5):assert twirl(D,j)==twirl(Ds[j],i)
    R2=mul(R,R)
    a=prodtrace(R,R);b=sum(prodtrace(x,x) for x in X)/5
    C=sum(prodtrace(d,d) for d in Ds)/5;d=prodtrace(R,R2)
    h=sum(prodtrace(r,mul(x,x)) for r,x in zip(Ds,X))/5
    eps=4*prodtrace(P,R2);s=F(4*K,N);c=1-s
    assert [C,a,b]==[c*c+sum(F(k,5)**j*sums[k] for k in range(5)) for j in (1,2,3)]
    assert sums[1]+sums[3]>=1-c*c
    assert max(F(0),(a+3*d)/4-h-(a-b))**2<=eps*(b-h)
    if K==6:assert eps==0 and a>=F(2,5)*C and a-b>=F(1,10)*(C-a)
    if K==2:assert sums[4]/(s*s)==F(9,25)
    print('rank',K,'C,a,b,d,h,epsilon',*(str(v) for v in (C,a,b,d,h,eps)))
if __name__=='__main__':
    certify_numbers()
    test(graph(),6)
    test(tilted(),2)
    print('All exact checks passed.')
