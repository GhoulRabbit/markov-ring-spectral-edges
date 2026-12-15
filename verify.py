"""Finite diagnostics for The spectral edges of a driven Markov ring.

Run with Python 3.12 and mpmath 1.3.0. The program reads no files.
Every acceptance test remains active under python -O.
"""

from fractions import Fraction as Q
from itertools import product
from mpmath import mp


def check(flag, details):
    if not flag:
        raise ValueError(details)


def check_identities():
    """Rational tests, including deliberately changed signs and terms."""
    gauges = reductions = 0
    for n in range(3, 13):
        g = [Q(i + 1, i + 3) for i in range(n)]
        f = [(-1)**i * u for i, u in enumerate(g)]
        for i in range(n):
            escape = Q(1, i + 1)
            a = escape * Q(i + 3, 2*i + 5)
            b = escape - a
            stay = 1 - escape
            r = (i + 1) % n
            left = (i - 1) % n
            direct = (-1)**i * ((1 + stay)*f[i] + a*f[r] + b*f[left])

            def gauge(sign, multiplier):
                u = g[r] * (sign if r == 0 else 1)
                v = g[left] * (sign if i == 0 else 1)
                return a*(g[i]-u) + b*(g[i]-v) + multiplier*stay*g[i]

            check(gauge((-1)**n, 2) == direct, ("gauge", n, i))
            if i in (0, n-1):
                check(gauge(-(-1)**n, 2) != direct, "twist control")
            if stay:
                check(gauge((-1)**n, 1) != direct, "holding control")
            gauges += 1

    def flow(ratio):
        return ratio/(ratio-1), 1/(ratio-1)

    ratios = [Q(5, 4), Q(3, 2), Q(3), Q(17)]
    for X, Y, delta, s in product(ratios, ratios, [Q(1,13), Q(1,1000)],
                                   [Q(1), Q(-2), Q(11,3)]):
        ax, bx = flow(X)
        ay, by = flow(Y)
        a, b = flow(X*Y)
        h = ay+bx
        check(ax+by == h and ax*ay == a*h and bx*by == b*h, "series identity")
        u, v = Q(2), Q(-3)
        mid = (bx*u + ay*v) / ((1-delta*s)*h)
        direct = ax*(u-mid), by*(v-mid)
        E = a*(u-v), b*(v-u)
        C = delta*ax*u, delta*by*v
        pencil = tuple(e-s*c + delta*s/(1-delta*s)*(e-s*c) for e,c in zip(E,C))
        check(pencil == direct, "two-edge elimination")
        changed = tuple(e-s*c + delta*s/(1-delta*s)*e for e,c in zip(E,C))
        check(changed != direct, "omitted mass correction control")
        reductions += 1
    print("Exact gauge rows", gauges)
    print("Exact two-edge eliminations", reductions)
    print("Incorrect twist, holding coefficient and mass correction detected")


# Fast endpoint. Interpolate critical values and reconstruct a stochastic ring.
Z = mp.mpf(0)
ONE = mp.mpf(1)


def cv(c, z, d=0):
    return mp.polyval([c[i]*mp.ff(i,d) for i in range(len(c)-1,d-1,-1)], z)

def one_case(n, F, frac, eps):
    m, r = divmod(n,2)
    ell = 2-r
    theta = mp.pi*ell/m
    H = 1-mp.cos(theta)
    nu = F*frac/(2*m)
    C = mp.cosh(F/2)/mp.cosh(m*nu)
    b = mp.cosh(nu)
    K = mp.cot(theta/2)*mp.tanh(nu)
    # Polynomial in ascending powers via Chebyshev recurrence.
    v = [ONE]+[Z]*m
    p = [b,-H*b]+[Z]*(m-1)
    for k in range(2,m+1):
        v,p = p,[2*b*(p[j]-(H*p[j-1] if j else 0))-v[j] for j in range(m+1)]
    p = [C*q for q in p]
    p[1] += r*eps*p[0]
    xs = [(1-mp.cos(j*mp.pi/m)/b)/H for j in range(1,m)]
    def V(s):
        return (mp.sqrt(1-2*eps*s) if r else ONE)*cv(p,s)
    def D(s):
        return (1-2*eps*s)*cv(p,s,1)-r*eps*cv(p,s)
    def DD(s):
        return (1-2*eps*s)*cv(p,s,2)-(2+r)*eps*cv(p,s,1)
    for _ in range(12):
        err = [(-1)**(j+1)*C-V(x) for j,x in enumerate(xs)]
        if max(max(abs(q) for q in err),max(abs(D(x)) for x in xs)) < mp.mpf('1e-107'):
            break
        M = mp.matrix([[(mp.sqrt(1-2*eps*x) if r else ONE)*x**j for j in range(2,m+1)] for x in xs])
        step = mp.lu_solve(M,mp.matrix(err))
        for i in range(m-1):
            p[i+2] += step[i]
        xs = [x-D(x)/DD(x) for x in xs]
    else:
        raise ArithmeticError('critical coordinates')
    if frac == 0:
        s = xs[ell-1]
    else:
        s = mp.mpc(1,-K)
        for _ in range(15):
            correction = (V(s)-(-1)**r*mp.cosh(F/2))*(1-2*eps*s)**(1-mp.mpf(r)/2)/D(s)
            s -= correction
            if abs(correction)<mp.mpf('1e-106'):
                break
    z = -mp.sqrt(1-2*eps*s)
    delta = 1+z.real
    bend = mp.mpf('0.5')+mp.mpf(r)/m
    norm_res = abs(-z.imag-K*delta-bend*K*(1+K**2)*delta**2)/(max(K,mp.mpf('1e-25'))*(1+K**2)**2*delta**3)
    check(norm_res < 25, ('bend',n,F,frac,norm_res))
    kappa = p[m]*(-1/(2*eps))**m
    Btarget = 1/(2*kappa)
    def U(x):
        return (x if r else 1)*cv(p,(1-x*x)/(2*eps))
    def Uprime(x):
        t = (1-x*x)/(2*eps)
        return r*cv(p,t)-(x*x if r else x)/eps*cv(p,t,1)
    pts = [mp.sqrt(1-2*eps*x) for x in xs]
    if r:
        pts.append(mp.findroot(lambda x: Uprime(x)/kappa, 1/mp.sqrt(n)))
    pts = sorted(pts+[-x for x in pts]+([] if r else [Z]))
    check(len(pts)==n-1, 'number of extrema')
    def residue(x):
        val = U(x)
        check(abs(val)>=1-mp.mpf('1e-90'), ('gap',val))
        check(abs(Uprime(x)/kappa)<mp.mpf('1e-92'), ('critical',x))
        j = mp.sign(val)
        A = -Btarget*j*(abs(val)+mp.sqrt(max(Z,val*val-1)))
        dp = mp.fprod(x-k for k in pts if x!=k)
        check(A/dp>0, 'sign')
        return A/dp
    rr = [residue(x) for x in pts]
    first = mp.sqrt(mp.fsum(rr))
    w = [v/(first*first) for v in rr]
    prev, now = [Z]*(n-1),[ONE]*(n-1)
    coeff = Z
    edges = [first]
    for _ in range(n-2):
        a = mp.fsum(t*x*u*u for t,x,u in zip(w,pts,now))
        check(abs(a)<mp.mpf('1e-85'), 'zero diagonal')
        nxt = [x*u-coeff*y for x,u,y in zip(pts,now,prev)]
        coeff = mp.sqrt(mp.fsum(t*y*y for t,y in zip(w,nxt)))
        edges.append(coeff)
        prev,now = now,[v/coeff for v in nxt]
    edges.append(Btarget/mp.fprod(edges))
    W = mp.matrix(n)
    for i,t in enumerate(edges):
        W[i,(i+1)%n] = t*mp.exp(F/(2*n))
        W[(i+1)%n,i] = t*mp.exp(-F/(2*n))
    u = [ONE]+list(mp.lu_solve(mp.eye(n-1)-W[1:,1:],W[1:,0]))
    check(min(u)>0, 'positive vector')
    P = mp.matrix(n)
    for i in range(n):
        for j in range(n):
            P[i,j] = W[i,j]*u[j]/u[i]
    stochastic = max(abs(sum(P[i,j] for j in range(n))-1) for i in range(n))
    check(stochastic<mp.mpf('1e-68'),('row sum',stochastic))
    Fback = mp.fsum(mp.log(P[i,(i+1)%n]/P[(i+1)%n,i]) for i in range(n))
    check(abs(Fback-F)<mp.mpf('1e-80'),('affinity',Fback))
    residual = abs(mp.det(z*mp.eye(n)-P)/(2*Btarget))
    check(residual<mp.mpf('1e-65'),('determinant',residual))
    check(all(P[i,(i+1)%n]>0 and P[(i+1)%n,i]>0 and P[i,i]==0
              for i in range(n)), "positive directions and zero diagonal")
    if not r:
        y = -z.imag
        exact = 2*(1-delta)*y-K*(2*delta-delta**2+y**2)
        check(abs(exact)<mp.mpf("1e-95"), "even boundary identity")
    if n == 5 and abs(F-mp.log(3))<mp.mpf("1e-50") and frac == ONE:
        print("Five-state fast boundary at F = log(3), epsilon = 1e-6")
        print("  clockwise probabilities", *(mp.nstr(P[i,(i+1)%n],20) for i in range(n)))
        print("  delta and y", mp.nstr(delta,20), mp.nstr(-z.imag,20))
    return norm_res, stochastic, abs(Fback-F), residual

# Sensitivity to holding at every site, with three possible cluster geometries.


def normalize_kernel(M):
    return mp.matrix([1]+list(mp.lu_solve(M[1:,1:],-M[1:,0])))

def check_branch(n,F,t,kind):
    m,e=divmod(n,2)
    al=F/(2*m)
    th=mp.pi*(2-e)/m
    D=mp.coth(al)*(1-mp.cos(th))
    K=mp.sin(th)/D
    X=D/t
    arcs=[mp.acoth(X)]*m
    if kind=='triple':
        p=t**mp.mpf('.36')
        arcs=[mp.acoth((1-p)*X),mp.acoth(p*X)]+arcs[1:]
    gap=(F/2-sum(arcs))/m
    G=[]
    k=0
    for j in range(m):
        G.append(arcs[k])
        k+=1
        if kind=='triple' and j==0:
            G.append(arcs[k])
            k+=1
        if kind=='singleton' and j==0:
            G.extend([gap/7,6*gap/7])
        else:
            G.append(gap)
    if len(G)!=n or min(G)<=0 or abs(sum(G)*2-F)>mp.mpf('1e-75'):
        raise ArithmeticError('affinity')
    c=[mp.coth(g) for g in G]
    v=[t**mp.mpf('.75')*(i%5) for i in range(n)]
    d=[(c[i]+c[i-1]+v[i])/2 for i in range(n)]
    L=mp.matrix(n)
    for i in range(n):
        L[i,i]=(c[i]+c[i-1])/2+v[i]
        L[i,(i+1)%n]=-(c[i]+1)/2*((-1)**e if i==n-1 else 1)
        L[i,(i-1)%n]=-(c[i-1]-1)/2*((-1)**e if i==0 else 1)
    scaled=mp.diag(d)
    def residual(s):
        return mp.det(L-t*s*scaled)/mp.fprod([mp.coth(a) for a in arcs])
    s=mp.findroot(residual,1-1j*K,solver='newton')
    M=L-t*s*scaled
    r=normalize_kernel(M)
    l=normalize_kernel(M.T)
    if mp.norm(M*r)>mp.mpf('1e-60') or mp.norm(M.T*l)>mp.mpf('1e-60'):
        raise ArithmeticError('eigenvector residual')
    Z=(l.T*scaled*r)[0]
    deriv=[(1-t*s/2)*l[i]*r[i]/Z for i in range(n)]
    ratios=[(u.imag+K*u.real)*m*D/(t*s.real*K) for u in deriv]
    slope_err=abs(-s.imag/(s.real*K)-1)
    return max(abs(u-1) for u in ratios),slope_err


# Slow endpoint. Solve the reduced problem, then test the original determinant.
def matrices(ga):
    n = len(ga)
    L = mp.matrix(n)
    for i,x in enumerate(ga):
        a = (mp.coth(x)+1)/2
        b = a-1
        j = (i+1)%n
        L[i,i] += a
        L[i,j] -= a
        L[j,j] += b
        L[j,i] -= b
    return L

def case(n,F,dt,split):
    m=n-1
    al = F/(2*m)
    th = 2*mp.pi/m
    K = mp.tanh(al)*mp.cot(th/2)
    D = mp.coth(al)*(1-mp.cos(th))
    if split=='regular':
        w=mp.mpf('0.5')
    elif split=='interior':
        w=mp.mpf('0.19')
    elif split=='singular':
        w=dt*4/(al*D)
    elif split=='mixed':
        w=mp.sqrt(dt)
    else:
        raise ValueError(split)
    x=al*w
    y=al-x
    # The fast state is m. The compressed closing edge joins m-1 to 0.
    L=matrices([al]*(m-1)+[x,y])
    M=matrices([al]*m)
    edge=mp.matrix(m)
    a=(mp.coth(al)+1)/2
    edge[m-1,m-1]=a
    edge[m-1,0]=-a
    edge[0,0]=a-1
    edge[0,m-1]=1-a
    C=mp.matrix(m)
    C[m-1,m-1]=dt*(mp.coth(x)+1)/2
    C[0,0]=dt*(mp.coth(y)-1)/2
    def test(tau,q):
        s=1-1j*q
        z=mp.det(M-s*tau*mp.eye(m)+dt*s/(1-dt*s)*(edge-s*C))
        return z.real,z.imag
    t,q=mp.findroot(test,(D,K))
    d=[(t-C[i,i])/dt for i in range(m)]+[L[m,m]]
    check(all(d[i]>L[i,i] for i in range(m)), 'feasibility')
    P=mp.eye(n)-mp.diag([1/e for e in d])*L
    check(max(abs(sum(P[i,j] for j in range(n))-1) for i in range(n))<mp.mpf("1e-65"),
          "slow row sums")
    check(abs(P[m,m])<mp.mpf("1e-65") and all(P[i,i]>0 for i in range(m)),
          "unique maximal escape")
    affinity=mp.fsum(mp.log(P[i,(i+1)%n]/P[(i+1)%n,i]) for i in range(n))
    check(abs(affinity-F)<mp.mpf('1e-60'), 'affinity')
    z=1-dt+1j*dt*q
    err=abs(mp.det(P-z*mp.eye(n))/dt**m)
    check(err<mp.mpf('1e-55'),('original determinant',err))
    curv=K*(1+K**2)/m
    predicted=curv*(1-(C[0,0]+C[m-1,m-1])/D)
    rel_err=abs((q-K)/dt-predicted)/curv
    check(rel_err<mp.mpf('2e-5'),('quadratic error',rel_err))
    return q, K, D, curv, err, rel_err


def run():
    check_identities()

    mp.dps = 125
    rows = [one_case(n,F,frac,mp.mpf("1e-6"))
            for n in range(5,13)
            for F in (mp.mpf(".01"),mp.log(3),mp.mpf("40"))
            for frac in (Z,mp.mpf(".4"),ONE)]
    print("Fast inverse constructions", len(rows), "at", mp.dps, "decimal digits")
    for title, values in zip(("max scaled cubic remainder", "max row sum error",
                               "max affinity error", "max scaled determinant residual"),
                              zip(*rows)):
        print(" ",title,mp.nstr(max(values),9))

    mp.dps = 95
    errors = []
    for n in range(5,11):
        for F in [mp.log(3),mp.mpf("20")]:
            for kind in (["singleton","triple"] if n%2 else ["pairs"]):
                a,_ = check_branch(n,F,mp.mpf("1e-5"),kind)
                b,c = check_branch(n,F,mp.mpf("1e-12"),kind)
                check(b < mp.mpf("1e-5") and b<a and c<mp.mpf("1e-5"),
                      ("holding derivatives",n,F,kind,a,b,c))
                errors.append(b)
    print("Holding families at two scales", len(errors), "at", mp.dps, "decimal digits")
    print("  max relative derivative error at 1e-12",mp.nstr(max(errors),9))

    mp.dps = 75
    dt = mp.mpf("1e-11")
    residuals, deviations, penalties = [], [], []
    for n in range(4,13):
        for F in [mp.mpf(".05"),mp.log(3),mp.mpf("40")]:
            results = [case(n,F,dt,w) for w in ["regular","interior","mixed","singular"]]
            q,K,D,curv,err,rel = results[0]
            check(all(q>r[0] for r in results[1:]), "split comparison")
            al = F/(2*(n-1))
            diff = (mp.coth(al*mp.mpf(".19"))+mp.coth(al*mp.mpf(".81")))/2-mp.coth(al/2)
            ratio = (q-results[1][0])*D/(curv*dt**2*diff)
            check(abs(ratio-1)<mp.mpf(".001"), ("split term",ratio))
            residuals.extend(r[-2] for r in results)
            deviations.extend(r[-1] for r in results)
            penalties.append(abs(ratio-1))
    print("Slow rings", len(residuals), "at", mp.dps, "decimal digits")
    print("  max scaled original determinant residual",mp.nstr(max(residuals),9))
    print("  max normalized quadratic error",mp.nstr(max(deviations),9))
    print("  max relative equal-split penalty error",mp.nstr(max(penalties),9))
    print("PASS")


if __name__ == "__main__":
    run()
