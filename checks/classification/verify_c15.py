"""Rational checks for the fourth moment argument in Section H.5. Run with Python 3.10 or later.

The two spinor tests continue the coupled estimates of Lemma E.10.
Then the Bernstein test covers the full three-variable domain for the
cubic estimate. The last test bounds the scalar Schur inequality on a
finite cover of the residual mass interval. Analytic inputs such as the
link spectral inequalities are explained in Appendices E and F.
"""
from fractions import Fraction as Q
from itertools import product
from math import comb, lcm

from verify_spinor_gap import check, times, D, mul, sq, add
from verify_coupled_gap import check_sign, coeffs


def spinor(small):
    if small:
        hi,z,eps,P2,kappa = map(Q, ('.495','.025','.084','.321','.11'))
        c,s0,mixed,ratio = map(Q, ('2.6792','8.5995','13.959','3.4406'))
        h = coeffs(532307,-9132,41597,39792,12731)
        n = coeffs(532252,-21692,103598,-73224,-120)
        j = coeffs(0,4530,320254,-43509,6320)
        p = coeffs(0,17921,-82396,-37675,-4499)
        a,b,L = coeffs(41373,268639,864165)
        Kmax = Q('34.45')
    else:
        hi,z,eps,P2,kappa = map(Q, ('.48','.04','.114','.48','.13'))
        c,s0,mixed,ratio = map(Q, ('2.593','8.546','12.908','3.392'))
        h = coeffs(539714,-9098,40830,39447,14291)
        n = coeffs(539643,-22589,104993,-75066,60)
        j = coeffs(0,4903,326005,-44221,6043)
        p = coeffs(0,19525,-84102,-37282,-8319)
        a,b,L = coeffs(44738,273033,908942)
        Kmax = Q('33.018')
    lo, shift, gamma = Q('.44'), Q('1.35'), Q('1.3')
    d, t, q = 1-hi, 7+hi, 6+hi
    check((1-lo)*(7+lo) < 7 and d*t > 0, 'Range of d*t')
    C = 14 / (d*(q+shift))**2
    W = 2 / (1-(1-d*t/7)**2)
    poly = add(sq([d, 1/t]), times(-1, mul(
        [7,1], [2/((q+shift)**2*C), 2/(W*t**2)])))
    check(min(poly) >= 0, 'Weighted Cauchy')
    check((C*(eps+(6+shift**2)*z)+W*z)/(1-z) < P2, 'X projection')
    check(6-gamma/(2*kappa) > 0, 'Mean coefficient')
    gain = gamma*(2-P2-kappa)
    check(5*hi + Q(5,6)*hi**2 < c, 'Twistor constant')
    check(12-10*hi-2*hi**2+gain > s0, 'Mixed potential constant')
    check(Q('6.6')+gain+Q('.45')*gamma/kappa < mixed, 'Mixed variance')
    alpha = Q(4,3)
    U = alpha**2*(Q('6.25')+4*c)/(4*(2*alpha-Q('.8'))-alpha**2)
    check(Q('1.771')*(1+U/6)**3 < ratio**2, 'Sobolev ratio')
    r,mu = hi/q, Q('7.3')
    K = r*(1+5*r)*(mu+36+6*hi)**2/((1-r)*Q('.97')*mu)
    check(K < Kmax, 'Rotation coefficient')
    z = [-1,0,0,0,1]


    J = add(times(Q(1, 4), add(sq(D(h)), sq(D(n)), sq(D(p)))),
            times(Q(1, 2), sq(D(j, 2))))
    check(J[0] == J[1] == 0, 'Dilation integral at zero')
    k = [v / (Q(i, 2) - Q('.8')) for i, v in enumerate(J)]
    V = add(sq(n), times(-1, sq(h)), sq(j), times(Q(1, 4), k))
    M = add(times(Q('6.25'), sq(h)), times(-6, sq(n)),
            times(-s0, sq(j)), times(mixed, sq(add(j, [0, 0, -b]))),
            mul(add(times(12 * a, p), [L]), z), times(6 * a**2, sq(z)),
            times(c, k), [0] * 6 + [ratio, 0, -1])
    check_sign(V, 'V')
    check_sign(M, 'M')
    print('Spinor checks through',hi)


def poly_value(x,h,t,plus):
    gp,gm = (1,x*x) if plus else (x*x,1)
    g=gp+gm
    a=(2*x*t+(gp-gm)*h)/6
    p=gp-5*gm
    f=g*h/2-2*a
    u=g-5*a*a-f*f
    ap=a*p*h
    cubic=(159+707*x**3) if plus else (159*x**3+707)
    return (10*ap-(p*h)**2/5+f*f/4+Q(112,405)*(p*h-Q(15,2)*a)**2
            +Q(3,8)*(2*u-30*a*a-ap)
            +Q(67,100)*a*h*(4*u-30*a*a-ap) -h*cubic/100-Q(76,100)*g)


def transform(d):
    # Convert samples at i/d to degree d Bernstein coefficients.
    rows = []
    for i in range(d+1):
        x = Q(i,d)
        rows.append([comb(d,j)*x**j*(1-x)**(d-j) for j in range(d+1)]
                    + [Q(i == j) for j in range(d+1)])
    for i in range(d+1):
        rows[i] = [z/rows[i][i] for z in rows[i]]
        for j in range(d+1):
            if i != j:
                rows[j] = [x-rows[j][i]*y for x,y in zip(rows[j],rows[i])]
    return [r[d+1:] for r in rows]


DEGREE=(8,4,3)
SIZE=9*5*4


def lines(axis):
    stride = [20,4,1][axis]
    width=DEGREE[axis]+1
    for i in range(0,SIZE,width*stride):
        for j in range(stride):
            yield [i+j+k*stride for k in range(width)]


def root_box(plus):
    # x in [0,1], h in [0,3], t in [-3,3].
    net = [poly_value(Q(i,8),Q(3*j,4),Q(2*k-3),plus)
           for i,j,k in product(range(9),range(5),range(4))]
    for axis,d in enumerate(DEGREE):
        matrix=transform(d)
        for indices in lines(axis):
            v = [sum(net[k]*c for k,c in zip(indices,row)) for row in matrix]
            for k,t in zip(indices,v):
                net[k] = t
    scale = lcm(*(x.denominator for x in net))
    return [int(x*scale) for x in net]


def split(net, axis):
    # de Casteljau at 1/2, suppressing a common denominator 2**d.
    left,right = [0]*SIZE, [0]*SIZE
    d=DEGREE[axis]
    for indices in lines(axis):
        a = [net[k] for k in indices]
        for j in range(d+1):
            left[indices[j]]=a[0]<<(d-j)
            right[indices[d-j]]=a[-1]<<(d-j)
            a=[u+v for u,v in zip(a,a[1:])]
    return left,right


def pointwise(plus):
    stack = [(0,root_box(plus),[(0,1)]*3)]
    count=maxdepth=0
    while stack:
        depth,net,box = stack.pop()
        count+=1
        maxdepth=max(maxdepth,depth)
        if max(net)<=0:
            continue
        (i,d),(j,f),(k,b)=box
        # The minimum of h^2+t^2 on the current box.
        p=max(0,2*k-b,b-2*k-2)
        num=9*(p*p*f*f+j*j*b*b)
        den=f*f*b*b
        if plus:
            if num>6*den or 5*i*i*num>6*d*d*den:
                continue
        elif 5*num>6*den:
            continue
        if depth >= 48:
            raise ArithmeticError(box)
        axis=depth%3
        for bit,side in enumerate(split(net,axis)):
            curr=list(box)
            i,d=curr[axis]
            curr[axis]=2*i+bit,2*d
            stack.append((depth+1,side,curr))
    print('Pointwise certificate, plus =',plus,':',count,'boxes, depth',maxdepth)

def scalar():
    # Upper bounds for rotation losses. The three mass intervals
    # start at 0, .025 and .04. alpha is greater than 2.236.
    p0, m0 = Q('.639'), Q('.724')
    check(Q(49,30)*Q(5,8)**2 < p0, 'Positive mean')
    check(Q(49,5)*(Q(55,84)+Q(5,72))**2*Q(3,8)**2 < m0, 'Negative mean')
    for row in [
        ('.025','.495','34.45','1.75','8.75','11.8','11.5'),
        ('.04','.48','33.018','2.23','9.6','14.5','8.1'),
        ('.087','.44','29.33','2.23','9.6','14.5','8.1')
    ]:
        mass,ell,K,k,Dp,Dm,loss = map(Q,row)
        gamma = (1+ell)*(6+ell)
        d = gamma-6
        y = Q(1,36)+Q(35,144)*mass
        check(Dp*(Q(1,15)+1/(12*k)) <= 1, 'D plus')
        check(Dm*(y/Q('6.25')+(1-y)/(7*k)) <= 1, 'D minus')
        low = Q('2.236')-Q('2.8')*mass
        Lp = gamma+K*(Q('11.2')-low**2)/49
        Lm = gamma+K*Q('11.2')/49
        check(d*Q('.8')+(Lp-Dp)*p0+(Lm-Dm)*m0 < loss,
              'Combined spectral loss')
        if mass==Q('.025'):
            check(gamma+K*Q('1.2')/49 < Dm and K*Q('1.2')/49 < Dp,
                  'Minus block losses')
            check(d*Q('1.025')*Q(3,8)**2 < Q('.54'), 'Minus block projection')
            check(K*10/49 < Dm, 'Plus block loss on negative mean')
            check(d*Q(5,8)**2*Q(5,3)+(gamma+K*(10-low*low)/49-Dp)*p0
                  < Q('5.8'), 'Plus block projection and loss')
        else:
            left = Q('.025') if mass==Q('.04') else Q('.04')
            for m in (left,mass):
                check((d-loss*m)*(1+Q('18.6')*m) > Q('4.867'),
                      'Concave lower bound on larger intervals')
    # For the small interval, lower bound the left side and upper
    # bound the right side of the last inequality in the proof of Lemma H.7.
    d = Q('3.710025')
    for i in range(128):
        a,b = Q(i,5120), Q(i+1,5120)
        low,high = d-Q('11.5')*b, d-Q('11.5')*a
        left = low + a*(low-Q(5,48))**2/(Q('.25')-a*low) - Q('2.76')
        plus = Q('1.25') + (high-Q(3,8)*d+Q('.54')*b)/6
        minus = Q('.75') + (high-Q(5,8)*d+Q('5.8')*b)/6
        u = Q('1.771')*b*Q('1.59')**2*plus**3
        v = Q('1.771')*b*Q('7.07')**2*minus**3
        diff = left**2-u-v
        check(left>0 and diff>0 and diff**2>4*u*v, 'Small residual range')
    print('All scalar checks passed')


if __name__ == '__main__':
    spinor(False)
    spinor(True)
    pointwise(False)
    pointwise(True)
    scalar()
