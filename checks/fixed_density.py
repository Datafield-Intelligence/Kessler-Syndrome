#!/usr/bin/env python3
"""Kessler density study, Phase 2B v0.4. Python 3.9+, standard library only.
Run: python3 checks/fixed_density.py
All enclosures use integer arithmetic. No input files or random numbers.
The single profile is (1.65,1.65,.55,.55) at mean density 1.10.
"""
from fractions import Fraction as F
from math import isqrt

D = 10**125                   # grid denominator
K, P, N = 60, 108, 400       # entrance series, local degree, unit steps
U = 10000                     # u = exp(r t) starts at 1/U
S0 = (F(33, 20), F(11, 20))
M = ((180,102,9,9),(102,180,9,9),(9,9,180,102),(9,9,102,180))
DIST = tuple(tuple(180 if i == j else 40 for j in range(4)) for i in range(4))

def check(ok, label):
    if not ok:
        raise ArithmeticError(label)

def ceil(a, b):
    return -((-a)//b)

class I:
    """Closed interval [l/D,h/D]. Arithmetic with outward rounding."""
    def __init__(self, l, h):
        self.l, self.h = l, h

    def __neg__(a):
        return I(-a.h, -a.l)

    def __add__(a,b):
        return I(a.l+b.l, a.h+b.h)

    def __sub__(a,b):
        return a+(-b)

    def __mul__(a,b):
        if isinstance(b, int) and b >= 0:
            return I(a.l*b, a.h*b)
        t = (a.l*b.l, a.l*b.h, a.h*b.l, a.h*b.h)
        return I(min(t)//D, ceil(max(t),D))

    def __truediv__(a,b):
        if isinstance(b, int) and b > 0:
            return I(a.l//b, ceil(a.h,b))
        check(b.l > 0, 'division interval not positive')
        return I(a.l*D//(b.h if a.l >= 0 else b.l),
                 ceil(a.h*D,b.l if a.h >= 0 else b.h))

    def sqrt(a):
        return I(isqrt(a.l*D), isqrt(a.h*D)+1)

def grid(x):
    a = F(x)*D
    return I(a.numerator//a.denominator, ceil(a.numerator,a.denominator))

def entrance(p):
    """Enclose the unique normalized orbit at t0 = -log(U)/r."""
    s = tuple(map(grid,S0))
    b = [[s[i]*(300-p if i == j else p)/1800 for j in range(2)]
         for i in range(2)]
    a,d = [b[i][i]*3 - (s[i]*(300-p)+s[1-i]*p)/1800 - grid(F(1,3))
           for i in range(2)]
    m,n = b[0][1]*3, b[1][0]*3   # A = ((a,m),(n,d))
    r = (a+d+((a-d)*(a-d)+m*n*4).sqrt())/2
    print('r in', show((F(r.l,D),F(r.h,D)),10))
    def resolvent(t):
        h, k = t-d, t-a
        det = h*k-m*n
        check(min(h.l,k.l,det.l)>0,'resolvent positivity')
        return h/det, m/det, n/det, k/det
    i0,j0,i1,j1 = resolvent(r*2)
    check(r.l*100 > 9*D and max((i0+j0).h,(i1+j1).h)<16*D,'resolvent norm')
    def birth(f):
        return [row[0]*f[0]+row[1]*f[1] for row in b]
    v = [m/((m+r-a)*2), (r-a)/((m+r-a)*2)]
    first = [-h/r for h in birth(v)] + v
    check(max(max(abs(h.l),abs(h.h)) for h in first)<D,'leading amplitude')
    # z = (stock deviation H,L, live H,L) with per-region live densities
    z = [None,first]
    for k in range(2,K+1):
        u = [grid(0) for _ in range(4)]
        for j in range(1,k):
            e,g = z[j],z[k-j]
            for i in range(2):
                same = e[i]*g[i+2]*(300-p)
                cross = e[i]*g[3-i]*p
                rev = e[1-i]*g[i+2]*p
                u[i] = u[i]-same-cross
                u[i+2] = u[i+2]+same*2+cross*3-rev
        l0,l1,h0,h1 = [a0/1800 for a0 in u]
        i0,j0,i1,j1 = resolvent(r*k)
        f = [i0*h0+j0*h1, i1*h0+j1*h1]
        z.append([(c-h)/(r*k) for c,h in zip((l0,l1),birth(f))]+f)
    # Each omitted coefficient is at most 80^(k-1) in sup norm.
    tail = ceil(D*80**K, U**K*(U-80))
    out = []
    for i in range(4):
        x = grid(0)
        for k in range(K,0,-1):
            x = (x+z[k][i])/U
        out.append(x+grid(S0[i] if i<2 else 0)+I(-tail,tail))
    y = [(x.l+x.h)//2 for x in out]
    err = sum(x.h-yi for x,yi in zip(out,y))
    return y, err, tail

def step(y, err, p):
    """Propose a polynomial, then certify its full differential defect.
    All polynomial coefficients are integers in units of 1/D.
    """
    c = [[yi] for yi in y]
    den = 1800*D
    res = 0
    for k in range(2*P+1):
        # k-th convolution coefficients of s_i f_j, including degrees > P.
        lo,hi = max(0,k-P),min(k,P)+1
        rev0 = c[2][lo:hi][::-1]
        rev1 = c[3][lo:hi][::-1]
        h = c[0][lo:hi]
        l = c[1][lo:hi]
        hh = (300-p)*sum(x*y0 for x,y0 in zip(h,rev0))
        hl = p*sum(x*y0 for x,y0 in zip(h,rev1))
        lh = p*sum(x*y0 for x,y0 in zip(l,rev0))
        ll = (300-p)*sum(x*y0 for x,y0 in zip(l,rev1))
        # ODE coefficients in units of 1/(D*den).
        rhs = (-hh-hl, -ll-lh,
               2*hh+3*hl-lh-(600*D*c[2][k] if k<=P else 0),
               2*ll+3*lh-hl-(600*D*c[3][k] if k<=P else 0))
        for row,b in zip(c,rhs):
            if k<P:
                div = den*(k+1)
                a = b//div
                row.append(a)
                res += abs(a*div-b)
            else:
                res += abs(b)
    # l1 logarithmic norm <= 1/2 on the exact error equation.
    check(all(5*sum(map(abs,row)) <= 3*D for row in c[2:]),'live polynomial bound')
    # exp(1/2) < 5/3. Sum of absolute residual coefficients bounds the integral.
    return [sum(row) for row in c], ceil(5*(err*den+res), 3*den)

def outward(bounds, places):
    lower,upper = bounds
    scale = 10**places
    return (F((lower*scale)//1,scale), F(-((-upper*scale)//1),scale))

def show(bounds, places=9):
    # Nonnegative outputs, with trailing zeros and no float conversions.
    def dec(x):
        z = int(x*10**places)
        return '%d.%0*d' % (z//10**places,places,z%10**places)
    a,b = outward(bounds,places)
    return '['+dec(a)+', '+dec(b)+']'

def integrate(p):
    y,err,tail = entrance(p)
    check(tail<=1 and err<=8, 'entrance precision')
    print('Initial radius and series tail per coordinate, units of 1/D:',err,tail)
    for _ in range(N):
        y,err = step(y,err,p)
    check(err*10**32*5 < 7*D, 'final l1 error >= 1.4e-32')
    print('Certified final l1 error < 1.4e-32')
    stocks = [outward((F(z-err,D),F(z+err,D)),11) for z in y[:2]]
    # Multiplicity two, with a single l1 radius for the reduced state.
    live_upper = F(2*(y[2]+y[3]+err),D)
    print('Stocks at T0 (each member):',*(show(a,11) for a in stocks))
    return stocks, live_upper

def margin(rows,low,high):
    """All five source rows. Independent coordinates in the full box."""
    w = (1,1,1,1,2)
    worst,rate = [],[]
    for row,q in zip(rows+(M[0],),w):
        drift = -F(q,3)
        hits = F(0)
        for j in range(4):
            c = F(row[j],1800)
            z = c*(3*w[j]-q)
            drift += z*(high[j] if z>=0 else low[j])
            hits += c*high[j]
        worst.append(drift/q)
        rate.append(hits/q)
    delta,beta = -max(worst),max(rate)
    check(delta>0,'uniform drift')
    print('Upper normalized drifts 0,1,2,3,O:',*(str(t) for t in worst))
    print('delta, beta, beta/delta:',delta,beta,beta/delta)
    return delta,beta

def certify(name,rows,lower,upper,wmax):
    print('\n'+name)
    check(all(sum(row)==300 for row in rows),'row sums')
    p = sum(rows[0][2:])
    for i,row in enumerate(rows):
        check(row[i]==180 and sum(row[2:] if i<2 else row[:2])==p,'pair reduction')
        check(all(row[j]==rows[j][i] for j in range(4)),'symmetry')
    stocks,live = integrate(p)
    check(0 < live < wmax,'live bound')
    print('Live density at T0 <', wmax)
    low,high = [[F(x,100) for x in pair for _ in range(2)] for pair in (lower,upper)]
    delta,beta = margin(rows,low,high)
    budget = wmax*beta/delta
    print('Remaining total hits/V strictly below',budget)
    # Using the rounded T0 intervals, debit the full hit budget to each coordinate.
    final = []
    for j,(a,b) in enumerate(stocks):
        check(a-budget-low[2*j] > F(4,100), 'lower clearance')
        check(high[2*j]-b > F(1,100), 'upper clearance')
        final.append((a-budget,b))
    total = tuple(2*(final[0][i]+final[1][i]) for i in range(2))
    final.append(total)
    fractions = []
    for label,(a,b),s0 in zip(('H each','L each','Total/V'),final,(*S0,2*sum(S0))):
        frac = (1-b/s0,1-a/s0)
        print(label, 'terminal stock',show((a,b)), 'hit fraction',show(frac))
        fractions.append(outward(frac,9))
    return fractions

if __name__ == '__main__':
    mm = certify('M/M',M,(60,43),(70,50),F(1,10**19))
    md = certify('M/D',DIST,(93,35),(100,45),F(11,10**11))
    check(mm[0][0]>md[0][1] and mm[1][1]<md[1][0] and
          mm[2][0]>md[2][1], 'unresolved comparison')
    print('\nM/M minus M/D overall (percentage points):',
          show((100*(mm[2][0]-md[2][1]),100*(mm[2][1]-md[2][0])),7))
    print('PASS: both deterministic box certificates and all comparisons.')
