"""Check the odd-length distance-two certificates using only rational arithmetic."""
from fractions import Fraction as F
from math import isqrt

# Rows contain the excluded rank and three free rational certificate parameters.
cases = [
    (9, 109, "0.884", "0.109", "1.366"),
    (11, 447, "0.843", "0.103", "0.995"),
    (13, 1823, "0.847", "0.084", "1.046"),
    (15, 7401, "0.8549", "0.0709", "1.103"),
    (17, 29953, "0.8618", "0.0614", "1.1535"),
    (19, 120936, "0.86935", "0.0542", "1.2002"),
]


def up(q):
    """A rational upper bound for the nonnegative square root."""
    q = F(q)
    assert q >= 0
    m = 10**14
    z = F(1 + isqrt((m*m*q.numerator)//q.denominator), m)
    assert z*z >= q
    return z


def certificate(n, K, lam, theta, w):
    lam, theta, w = map(F, (lam, theta, w))
    assert n >= 9 and n % 2 and theta > 0 and w >= 0
    s = F(K, 2**(n-2))
    c = 1-s
    r = F(1,n)
    q = F(n+3,4*n)
    t = 1-2*r
    u, p = r+t, r*t
    H = n*c*s-1+c*c
    v = H/(n-3)
    a0 = u*c*s-p*(1-c*c)+c*c
    b0 = (u*u-p)*c*s-p*u*(1-c*c)+c*c
    D = a0-q*c
    assert 0 < s < 1 and (n-1)*s>1 and H >= 0 and D >= 0
    J = range(2,n-2)
    x = [k*r for k in range(n+1)]
    f = [z*z-u*z+p*(k%2) for k,z in enumerate(x)]
    h = [z**3-(u*u-p)*z+u*p*(k%2) for k,z in enumerate(x)]
    g = [-f[k]+2*(1-k%2)*z*(z-q) for k,z in enumerate(x)]
    beta = [-2*((2*(k%2)-1)*(z-q)-r+q) for k,z in enumerate(x)]
    beta[n] = F(0)  # the shadow test already eliminated ell_n
    assert all(g[k]>0 and f[k]<=0 for k in J)
    assert f[1]==h[1]==f[n-2]==h[n-2]==0 and f[n-1]==0

    # Bound adjacent-layer coefficients by d_j sqrt(M y_j).
    def collect(coeff):
        assert coeff[1] == 0
        values = [F(0)]*(n+1)
        for k in range(2,n-1):
            j = min(k,n-3)
            ell = 2*k-1-j
            cap = H/(ell-ell%2) if ell!=1 else n*c*s
            values[j] += abs(coeff[k])*up(k*cap*r/s)
        return values

    alpha = n*s*g[n-1]-(u-q+2*(q-r)+2*(1-r)*c+(1-q)*(s-c)/s)
    alpha0 = alpha-abs(beta[n-1])*up(2*v)
    cost = collect(beta)
    L2 = sum(cost[j]**2/g[j] for j in J)
    assert alpha0 > L2/4
    Tmax = D/(1-L2/(4*alpha0))
    Mmax = Tmax/alpha0

    # Finite comparison with the second-order estimate.
    A = 2+q-r-2*r*r
    B = 2*u
    C = q+r-2*r*r
    J0 = 1+q-2*r
    mx = max([F(1)]+[-f[k]/g[k] for k in J])
    eta = (1-r)*(1-2*r)
    psi = lambda z: 1-2*q+2*q*z-z*z+eta*(z-z*z-(1-z)**2/(n-1))
    z0 = (2*q+eta*(1+2*r/(1-r)))/(2*(1+eta/(1-r)))
    psi0 = psi(z0)
    assert 0 <= z0 <= 1 and all(psi0 >= psi(z) for z in x)
    G = psi0*c*up(1/s)
    t0 = c-a0
    bet = r*(lam-r)
    ff = [z*z-lam*z+bet*(j%2) for j,z in enumerate(x)]
    assert ff[1]==0 and bet >= 0
    h0 = B*b0-A*a0+C*c-t0*t0/s-w*D-(mx*Tmax+abs(lam-u)*Mmax)**2/s
    gu = A-B*u-2*t0/s+w-2*(1+1/theta)*bet*bet/p
    coeff = [B*h[j]-(A-2*t0/s)*f[j]-4*(1+theta)*ff[j]**2+w*g[j]
             for j in range(n+1)]
    h0 += min(0,coeff[n-2])*v
    gm = (B*(u*u-p)-A*u-2*t0*(lam-u)/s+(n-1)*r*r
          -2*(lam-r)*u*u+(lam*lam-r*r)*r+coeff[n-1]*n*s
          +w*(alpha-g[n-1]*n*s)-psi0*up(n*Mmax/s))
    linear = [J0*z-2*(lam-r)*(z*z+(z-r)**2)-w*beta[j]
              for j,z in enumerate(x)]
    linear[n-1] += (lam*lam-r*r)*r/s
    gm += (1+c)*linear[1]-c*linear[n]-abs(linear[n-1]-linear[1])*up(2*v)
    d = collect([v-linear[1] for v in linear])
    assert gu >= 0 and min(coeff[j] for j in J)>0
    gamma = gm-sum(d[j]**2/coeff[j] for j in J)/4
    assert gamma > 0
    gap = h0 - G*G/(4*gamma)
    assert gap > 0 and gu >= F('0.00054') and gamma >= F('5.3')
    assert min(coeff[j] for j in J) >= F('0.00070')
    return [n,K-1] + [(10**9*z).__floor__() for z in
                       (gu,min(coeff[j] for j in J), gamma, gap)]


def constants():
    """Rational margins in the large-n proof and fourth difference."""
    s, r = F("0.983"), F(1,101)
    a = F(5,3)
    z, z2, m, C = map(F,["0.134","1.07","1.34","1.011"])
    assert 1-r*a > s and (1-r)*s*s-r > F("0.94") > 1/z2
    assert z2*a*r < z*z and z2*a < m*m and 1+z2*r < C
    assert z2*(1+up(2*C*r*a/(1-2*r))/s) < F("1.3")
    assert F(25,32)*(m+z*z2) < F("1.17")
    assert F(5,4)*(m+(r*a/s+z)*z2) < F("1.89")
    lam = F(5,8)
    assert max(4*lam**3/27,(1-lam)**2/5) < F(1,25)
    assert 4*m*C/25 + 4*lam*up(F("1.3")*C)*F(3,8) + lam**2*F("1.3")*r < F("1.32")
    assert F(7,4)-2*r > F("1.73")
    loss = F(3,2)*m
    assert F(25,32)*z2+F(1,2)+loss/4+F("1.17")+F("1.89")+F("1.32")-F("1.73") < F("4.5")
    assert F(45,8)*C-F(49,10)*(F(1,4)-loss*r) < F("4.6")
    assert (F("4.5")+F("4.6"))*F(32,25) < 12
    assert 4*lam*lam*(1/lam-1)**4-(4*lam*lam-1) == -F(9,25)


if __name__ == "__main__":
    constants()
    print("n | K_max <= | floors of 10^9 times gu, min(coeff), gamma, gap")
    for row in cases:
        print(" | ".join(map(str,certificate(*row))))

