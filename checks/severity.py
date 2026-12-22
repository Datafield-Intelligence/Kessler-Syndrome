#!/usr/bin/env python3
"""Phase 3A v0.5. Run with Python 3 and SymPy (tested with SymPy 1.14).
Two critical points only. Exact four-region algebra, then rational bounds
on the displayed coefficients. No input files, trajectory runs or sampling.
"""
from math import isqrt
import sympy as sp

R, mat, eye = sp.Rational, sp.Matrix, sp.eye
mu, kappa = R(1, 3), R(1, 6)
M = mat([[180,102,9,9],[102,180,9,9],[9,9,180,102],[9,9,102,180]])/300
D = (140*eye(4) + 40*sp.ones(4,4))/300
E = mat([[1,0],[1,0],[0,1],[0,1]])    # lift per-region class coordinates
w2 = mat([R(3,2),R(1,2)])
w = E*w2
ones = sp.ones(4,1)

def check(ok, what):
    if not ok:
        raise ArithmeticError(what)

def clean(x):
    return sp.expand(sp.radsimp(sp.cancel(x)))

def zero(m, what):
    check(all(clean(x) == 0 for x in m), what)

def diag(x):
    return sp.diag(*x)

def arm(name, W, x):
    print('\n'+name)
    C = kappa*W
    Q = mat([[1-x,x],[x,1-x]])
    zero(W*E-E*Q, 'class sums')
    zero(W.T-W, 'symmetry')
    zero(E.T*E-2*eye(2), 'pair multiplicity')
    B = lambda h: diag(h)*C.T
    L = lambda h: 3*B(h)-diag(C*h)     # DA[h], including consumed striker
    G = 3*diag(w2)*Q.T-diag(Q*w2)
    zero(L(w)*E-kappa*E*G, 'full and reduced stock rays')
    rad = 1-x+7*x*x
    root = sp.sqrt(rad.p)
    check(sp.sqrt(rad.q).is_Integer and not root.is_Integer, 'radical')
    lam = 2-3*x+sp.sqrt(rad)
    star = clean(mu/(kappa*lam))
    s = star*w
    A = L(s)-mu*eye(4)
    t = clean(G[1,0]/(lam-G[1,1]))
    vH = clean(1/(2*(1+t)))
    lH = clean((1+t)/(1+3*t**2))
    v = E*mat([vH,clean(vH*t)])
    ell = E*mat([lH,clean(3*lH*t)])
    zero(A*v, 'right critical vector')
    zero(ell.T*A, 'left critical vector')
    zero(mat([sum(v)-1,ell.dot(v)-1]), 'normalization')
    zero(A*E-E*(star*kappa*G-mu*eye(2)), 'critical pair block')
    # Remaining pair eigenvalue is the trace because the first one is zero.
    rest = [clean(star*kappa*G.trace()-2*mu)]
    for j in (0,2):
        e = eye(4)[:,j]-eye(4)[:,j+1]
        eig = clean((A*e)[j])
        zero(A*e-eig*e, 'within-pair mode')
        rest.append(eig)
    d = (B(s)*v).applyfunc(clean)
    psi = mat([clean(ell.dot(L(e)*v)) for e in eye(4).columnspace()])
    alpha, b = clean(psi.dot(w)), clean(psi.dot(d))
    zero(mat([alpha-mu/star, b-ell.dot(L(d)*v)]), 'crossing and feedback')
    zero(mat([psi[0]-kappa*vH*lH*(2*(1-x)+3*x*t*(1-t)),
              psi[2]-kappa*vH*lH*(6*(1-x)*t*t+x*(9*t-1))]), 'sign formulas')
    c = clean(2*alpha/b)
    loss = (c*d).applyfunc(clean)
    frac = [clean(loss[j]/s[j]) for j in (0,2)]
    total = clean(sum(loss))
    overall = clean(total/(4*star))
    # Linear and quadratic checks of the log identity. The row identity
    # below eliminates the integrated stable correction without inverting A.
    h = s.applyfunc(lambda a: clean(1/a-1))
    zero(h.T*B(s)+ones.T*A/2, 'endpoint row identity')
    zero(mat([h.dot(d),sum(d)-mu/2,total-c/6,
              overall-(3*frac[0]+frac[1])/4]),'normalization and endpoint')
    P = v*ell.T
    for k in [w,d]:
        z = h.dot(B(k)*v) + ones.dot((eye(4)-P)*L(k)*v)/2
        zero(mat([z-sum(k[i]*d[i]/s[i]**2 for i in range(4))
                  +ell.dot(L(k)*v)/2]), 'quadratic identity')

    # Enclose each a+b sqrt(n) by monotonicity using an integer square root.
    scale = 10**25
    r0 = R(isqrt(int(rad.p)*scale**2),scale)
    def bounds(y):
        y = clean(y)
        q = y.coeff(root)
        p = sp.expand(y-q*root)
        check(p.is_Rational and q.is_Rational, 'quadratic field')
        ends = (p+q*r0, p+q*(r0+R(1,scale)))
        return min(ends),max(ends)
    check(all(bounds(t0)[1]<0 for t0 in rest),'stable complement')
    check(all(bounds(t0)[0]>0 for t0 in [*v,*ell,b,alpha,d[2],d[0]-d[2]]),
          'positivity')
    check(bounds(psi[2])[1]<0 if name=='M/M' else bounds(psi[2])[0]>0,
          'sparse sensitivity')
    numbers = dict(a_star=star, alpha=alpha, b=b, c=c, v_H=v[0], v_L=v[2],
                   ell_H=ell[0], ell_L=ell[2], d_H=d[0], d_L=d[2],
                   psi_H=psi[0], psi_L=psi[2], stable_pair=rest[0],
                   stable_H=rest[1], stable_L=rest[2], loss_H=loss[0],
                   loss_L=loss[2], loss_total=total, fraction_H=frac[0],
                   fraction_L=frac[1], fraction_all=overall)
    out = {}
    for key,val in numbers.items():
        a,b0 = out[key] = bounds(val)
        # Check that every number in the interval rounds the same way.
        for digits in (6,8,10):
            unit = 10**digits
            n = int(sp.floor(unit*a+R(1,2)))
            check(n==sp.floor(unit*b0+R(1,2)),'uncertain rounding')
        sign = '-' if n<0 else ''
        print(f'{key:17} {sign}{abs(n)//unit}.{abs(n)%unit:010d}')
    return out

if __name__=='__main__':
    mm = arm('M/M',M,R(3,50))
    md = arm('M/D',D,R(4,15))
    for key in ('loss_H','loss_L','loss_total','fraction_L'):
        check(md[key][0] > mm[key][1],key)
    for key in ('fraction_H','fraction_all'):
        check(mm[key][0] > md[key][1],key)
    print('\nPASS. Exact identities, signs, normalization and slope orderings.')
