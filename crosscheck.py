"""Independent audit of the coefficients, trace identities and finite rank tests.
Python 3.10+, NumPy.  Only check.py is needed for the exact rational certificate.
"""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
from math import comb, sqrt
import numpy as np
import check


def alternate(n, K, lam, theta, w):
    """Start before interpolation. Evaluate affine forms on coordinate vectors."""
    s = K / (1 << (n-2))
    c = 1-s
    r = 1/n
    q = (n+3)/(4*n)
    u = 1-r
    eta = u*(1-2*r)
    p = r*(1-2*r)
    jset = list(range(2,n-2))
    x = np.arange(n+1)/n
    sign = (-1.)**(n-np.arange(n+1))
    odd = (1+sign)/2
    v = np.zeros(n+1)
    v[1] = n*c*s
    v[2:n-1] = (v[1]-1+c*c) / (np.arange(2,n-1)-odd[2:n-1])
    e = r*(lam-r)

    # Each vector has coordinates (constant, M, pU, y_2,...,y_{n-3},
    # ell_2,...,ell_{n-1}).  The dependent variables are solved
    # directly from the first-moment, shadow and adjacent-layer equations.
    d = 3+len(jset)+n-2
    data = np.eye(d)
    one, bias, slack = data[:3]
    y = np.zeros((n+1,d))
    ell = np.zeros_like(y)
    y[2:n-2] = data[3:3+len(jset)]
    ell[2:n] = data[3+len(jset):]
    y[n] = c*c*one
    y[n-1] = n*s*bias
    y[1], y[n-2] = np.linalg.solve(
        [[r,1-2*r],[1,1]], [c*one+bias-x@y, one+slack/p-odd@y])
    ell[n] = -c*bias
    ell[1] = bias-ell.sum(axis=0)
    a = x**2@y
    b = x**3@y
    Delta = -x@ell
    eps = r*(bias+ell[n-1]/s)
    corr = u**2*bias+(x**2+(x-r)**2)@ell
    shadow = (sign*x*(x-q))@y-2*(sign*(x-q))@ell+(1-q)*(s-c)/s*bias
    sj = slice(3,3+len(jset))
    sl = slice(3+len(jset),d)
    D = shadow[0]
    assert abs(shadow[2]+1)<1e-10

    def collect(ell_coeff):
        charge = np.zeros(n+1)
        for k,z in enumerate(ell_coeff[:-1],2):
            j = k if k < n-2 else k-1
            other = k-1 if j == k else k
            charge[j] += abs(z)*sqrt(k*v[other]/(n*s))
        return charge[jset]

    alpha0 = -shadow[1]-abs(shadow[-1])*sqrt(2*v[n-2])
    L2 = sum(collect(shadow[sl])**2/(-shadow[sj]))
    Tmax = D/(1-L2/(4*alpha0))
    Mmax = Tmax/alpha0
    trace = c*one-a+lam*bias
    err = max(1., max(trace[sj]/(-shadow[sj])))*Tmax+abs(trace[1])*Mmax

    # Obtain the largest eigenvalue multiplier by interpolating three values.
    def error(t):
        return 1-2*q+2*q*t-t*t + eta*(t-t*t-(1-t)**2/(n-1))
    aa,bb,cc = np.polyfit([0,.5,1],[error(0),error(.5),error(1)],2)
    vertex = -bb/(2*aa)
    psi = error(vertex)
    G = psi*c/sqrt(s)
    h2_upper = (1+q)*(a+Delta)-q*c*one
    h22_lower = (n*h2_upper-2*(a+Delta)+c*one)/(n-1)
    lower = eta*(2*n/(n-2)*(b-h2_upper+2*r*Delta+r*r*bias)
                 -a+h22_lower+r*bias)-psi*sqrt(n*Mmax/s)*bias
    F = x*(x-lam)+e*odd
    Fpen = F.copy()
    Fpen[n-2] = 0.0
    upper = ((2*trace[0]*trace+(err**2-trace[0]**2)*one)/s
             +4*(1+theta)*Fpen[2:n]**2@y[2:n]
             +2*(1+1/theta)*e**2*slack/p
             +2*(lam-r)*corr+(r*r-lam*lam)*eps)
    gap = lower-upper-w*shadow
    gamma = (gap[1]-abs(gap[-1])*sqrt(2*v[n-2])
             -sum(collect(gap[sl])**2/(4*gap[sj])))
    # y_{n-2} has coefficient -4(1+theta)F[n-2]^2.
    value = gap[0]-4*(1+theta)*F[n-2]**2*v[n-2]-G*G/(4*gamma)
    return np.array((gap[2], min(gap[sj]), gamma, value))


def matrix_check(V):
    """Test the identities on full matrices, without using Pauli enumeration."""
    n = 5
    N,K = V.shape
    assert N == 2**n
    tau = lambda F: np.trace(F).real/N
    norm2 = lambda F: np.vdot(F,F).real/N
    mean = lambda a: sum(a)/len(a)
    def close(A,B):
        assert np.allclose(A,B,atol=1e-11,rtol=1e-11),(A,B)
    close(V.T.conj()@V,np.eye(K))
    P = V@V.T.conj()
    I = np.eye(N)
    B = I-4*P
    s = 4*K/N
    c = 1-s
    q = (n+3)/(4*n)
    r = 1/n
    X,Y,Z = [],[],[]
    for i in range(n):
        def embed(t):
            return np.kron(np.kron(np.eye(1<<i),t),np.eye(1<<(n-1-i)))
        X.append(embed([[0,1],[1,0]]))
        Y.append(embed([[0,-1j],[1j,0]]))
        Z.append(embed([[1,0],[0,-1]]))
    local = [[X[i],Y[i],Z[i]] for i in range(n)]
    def erase(F,i):
        return (F+sum(U@F@U for U in local[i]))/4
    def ave(F):
        return mean([erase(F,i) for i in range(n)])
    spin = np.linalg.multi_dot(Y)
    flip = lambda F: spin@F.T@spin
    z = [tau(P@A)*4/s for A in Z]
    D = [erase(B,i) for i in range(n)]
    M = s*mean([t*t for t in z])
    R = mean(D)
    Yp = ave(R)
    Delta = mean([tau((A@A-A)@ave(A)) for A in D])
    eps = 4*norm2(P@R)
    a = norm2(R)
    b = tau(R@Yp)
    W = 4*norm2(P@(Yp-r*R))
    h = mean([tau(A@ave(A)@ave(A)) for A in D])
    h2 = mean([tau(A@erase(A,i)@erase(A,i)) for A in D for i in range(n)])
    for i,A in enumerate(D):
        for pauli,t in zip(local[i],(0,0,z[i])):
            close(P@pauli@P,t*P)
        assert -1e-12 <= z[i] < 1
        close(A@P,-z[i]*Z[i]@P)
        close(A@A-A,4*z[i]*erase(Z[i]@P,i))
        close(norm2(A),c+s*z[i]**2)
        close(tau(A@A@A),c)
    layers = [B]
    for i in range(n):
        updated = [np.zeros_like(P,dtype=complex) for _ in range(len(layers)+1)]
        for j,A in enumerate(layers):
            updated[j+1] += erase(A,i)
            updated[j] += A-erase(A,i)
        layers = updated
    x = np.arange(n+1)/n
    y = np.array(list(map(norm2,layers)))
    ell = np.array([0]+[mean([z[i]*tau(Z[i]@layers[k-1]@erase(layers[k],i))
                             for i in range(n)]) for k in range(1,n+1)])
    for k,A in enumerate(layers):
        close(ave(A),x[k]*A)
    close(x@y,c+M)
    close(x**2@y,a)
    close(x**3@y,b)
    close(y[n-1],n*s*M)
    close(y[1::2].sum()-1,8*tau(P@flip(P)))
    close(sum(ell),M)
    close(ell[-1],-c*M)
    close(-x@ell,Delta)
    close(r*(M+ell[-2]/s),eps)
    close(4*tau(R@P@Yp),(1-r)**2*M+(x**2+(x-r)**2)@ell)
    close(4*mean([norm2(P@erase(A,i)) for A in D for i in range(n)]),a-h2)
    close(4*mean([norm2(P@(ave(A)-r*A)) for A in D]),b-h+2*r*Delta+r*r*M)
    eta = (1-r)*(1-2*r)
    assert a-h2-r*M+W/eta+1e-11 >= 2*n/(n-2)*(b-h+2*r*Delta+r*r*M)
    sign = (-1.)**(n-np.arange(n+1))
    G = [A@A-A for A in D]
    S = [A@A-z[i]**2*I for i,A in enumerate(D)]
    op = lambda A: ave(flip(A))-q*flip(A)
    close(mean([tau(A@op(A)) for A in D]),(sign*x*(x-q))@y)
    close(mean([tau(A@op(H)) for A,H in zip(D,G)]),-(sign*(x-q))@ell)
    ss = mean([tau(A@op(A)) for A in S])
    assert ss >= -1e-11
    assert ss <= (sign*x*(x-q))@y-2*(sign*(x-q))@ell+(1-q)*(s-c)*M/s+1e-11
    print(f"matrix n={n}, rank={K}, z^2={sum(t*t for t in z):.6f}, "
          f"W={W:.8g}, shadow={ss:.8g} OK")


def examples():
    # Cycle-graph code, with a cyclic orbit of five words and the zero word.
    words = [0]+[int(('11010'*2)[i:i+5],2) for i in range(5)]
    def parity(x):
        return (x & (((x<<1)&31)+(x>>4))).bit_count()
    V = np.array([[(-1.)**(parity(x)+(x&w).bit_count()) for w in words]
                  for x in range(32)])/sqrt(32)
    matrix_check(V)
    # Two code vectors with one biased marginal.
    U = np.zeros((32,2))
    for j,(a,b) in enumerate([(0,3),(5,6)]):
        U[[a,15-a],j] = 2/sqrt(10)
        U[[16+b,31-b],j] = 1/sqrt(10)
    matrix_check(U)
    # A rank-one code with all marginals biased, including two-body terms.
    A = np.zeros((32,1))
    A[0,0],A[-1,0] = 2/sqrt(5),1/sqrt(5)
    matrix_check(A)


def symmetry_tests():
    # Restricted eigenspaces of nonnormal products, using independent SVDs.
    rng = np.random.default_rng(20261227)
    for n in (2,4,6):
        for b in (np.ones(n)*.25, rng.uniform(0,.4,size=n)):
            G = np.eye(1)
            sums = np.array([0.0])
            for z in b:
                G = np.kron(G, [[0,np.exp(z)],[np.exp(-z),0]])
                sums = np.column_stack((sums+z,sums-z)).ravel()
            d = len(sums)//2
            def eigenspace(a):
                Q = np.linalg.svd(G-a*np.eye(2*d))[2].T[:,d:]
                assert np.linalg.norm(G@Q-a*Q)<1e-10
                assert np.linalg.norm(Q.T@np.diag(sums)@Q-Q.T@np.diag(sums*np.tanh(sums))@Q)<1e-10
                return Q
            singular = np.linalg.svd(eigenspace(1).T@eigenspace(-1),compute_uv=False)
            target = np.sort(np.abs(np.tanh(sums)))[::2]
            assert np.linalg.norm(np.sort(singular)-target)<1e-10
    print("Nonnormal product eigenspaces OK")


if __name__ == "__main__":
    for row in check.cases:
        n,K,*args = row
        test = alternate(n,K,*map(float,args))
        expected = np.array(check.certificate(*row)[2:])/1e9
        assert np.max(np.abs(test-expected)) < 1.001e-9,(n,test-expected)
        print(f"n={n}, excluded rank={K}, gap={test[-1]:.12f} OK")
    examples()
    symmetry_tests()
    assert 6*comb(24,12) < 2**24
    for m in range(1,70):
        assert 2*max(comb(2*m,m),2*comb(2*m,m-1)) <= 4**m
    for n in range(3,102,2):
        m = (n-3)//2
        assert sum(comb(n,j) for j in range(m,-1,-2)) == 2**(n-2)-comb(n-1,m+1)//2
    print("Parity-sector counts OK")

