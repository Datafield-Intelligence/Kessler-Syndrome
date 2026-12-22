"""Full row-parent critical calculation, Python 3.9+, standard library.
No simulation. The sole supercritical fixed-point check is at the paper's a=1.10.
"""
from decimal import Decimal as D, getcontext
getcontext().prec = 55
M = [[180,102,9,9],[102,180,9,9],[9,9,180,102],[9,9,102,180]]
W_D = [[180 if i==j else 40 for j in range(4)] for i in range(4)]
mu = D(1)/3
w = [D('1.5')]*2+[D('0.5')]*2

def dot(x,y):
    return sum(a*b for a,b in zip(x,y))

def rates(row,a):
    g = [a*x*y/1800 for x,y in zip(row,w)]
    nu = mu+sum(g)
    return nu,[3*t/nu for t in g]

def fixed_point(W,a):
    K = [rates(row,a)[1] for row in W]
    ko = rates(M[0],a)[1]
    u = [D(1)]*4
    def g(x):
        z=1-x
        return (1-(z*z+z**3+z**4)/3)/3
    for j in range(3000):
        y = list(map(g,u))
        nxt = [dot(row,y) for row in K]
        if max(abs(x-z) for x,z in zip(u,nxt))<D('1e-47'):
            return 1-(1-dot(ko,y))**6
        u = nxt
    raise ArithmeticError('convergence check')

for label,W in [('M/M',M),('M/D',W_D)]:
    x = D(sum(W[0][2:]))/300
    lam = 2-3*x+(1-x+7*x*x).sqrt()
    a = 2/lam
    nv,K = zip(*(rates(row,a) for row in W))
    ko = rates(M[0],a)[1]
    # Full check of a class-constant right vector h, h_0=1.
    t = (1-sum(K[0][:2]))/sum(K[0][2:])
    h = [D(1)]*2+[t]*2
    # Reversibility weight for K: w_i nu_i.
    left = [wi*ni*hi for wi,ni,hi in zip(w,nv,h)]
    left = [a0/dot(left,h) for a0 in left]
    err = [abs(dot(row,h)-v) for row,v in zip(K,h)]
    err += [abs(dot(row,left)-v) for row,v in zip(zip(*K),left)]
    err.append(abs(dot(left,h)-1))
    if max(err)>D('1e-48') or min(h+left)<=0:
        raise ArithmeticError('Perron check failed')
    # dK_ij/da = 3 mu C_ij w_j / nu_i^2
    kp = [[3*mu*D(val)*wi/(1800*nu**2) for val,wi in zip(row,w)]
          for row,nu in zip(W,nv)]
    derivative = dot(left,[dot(row,h) for row in kp])
    denom = dot(left,[y*y for y in h])
    gamma = D(9)/10*derivative/denom
    mult = dot(ko,h)
    print(label)
    for name,y in zip(('a_star','h_L','left_Kprime_h','left_h_squared','gamma',
                       'ko_h','six_slope','pi_at_1.10','max_residual'),
                      (a,t,derivative,denom,gamma,mult,6*gamma*mult,
                       fixed_point(W,D('1.10')),max(err))):
        print(f'{name:<17} {y:.14g}')
