"""Exact scalar checks for the joint bounds in Section E.3. Standard library only."""
from verify_spinor_gap import Q, times, add, mul, D, sq, check
from verify_coupled_gap import coeffs, check_sign

def row(*v):
    return [Q(t) for t in v]

def K(l,m):
    a=l/(6+l)
    return a*(1+5*a)*(m+36+6*l)**2/((1-a)*Q('.97')*m)

def rotation():
    o,x,y,d,b,c,w = [[Q(i==j) for j in range(7)] for i in range(7)]
    B = add(times(2,o),times(Q('.75'),x),times(-1,y))
    Z = add(b,c,times(Q('-.75'),d),times(-1,y),times(2,w))
    C = [add(x,times(-1,d)),add(B,times(-1,b)),
         add(times(2,o),times(-7,x),times(-1,y),times(Q('.6'),B),
             times(Q(5,3),add(o,times(-1,x)))),
         add(times(Q(5,6),add(times(13,x),times(2,o),times(-1,y),times(-1,c))),times(-1,Z)),
         add(times(Q('.35'),Z),times(Q(20,7),add(y,times(-1,d))),times(2,w)),
         add(times(Q('.45'),b),times(Q(20,9),add(y,times(-1,d))),
             times(-7,d),y,times(-1,w))]
    L = add(times(Q('1.49'),b),times(Q('12.25'),d),times(Q('.98'),c))
    weights = row('11439598347/2363423000','3978312873/2954278750',
                  '472503807/295427875','994192164/1477139375',
                  '214336598/295427875','181031949/295427875')
    check(min(weights)>0 and Q('.35')*weights[4]<weights[3],'multiplier signs')
    result=add(L,*(times(v,t) for v,t in zip(weights,C)))
    check(not any(result[1:]) and result[0]<Q('11.599'),'rotation identity')
    m,l=Q('7.75'),Q('.44')
    lower=((1+l)*(6+l)-m)/K(l,m)
    check(Q('11.599')/(4*Q('7.475')**2)<Q('.0519')<Q('.054')<lower,'rotation bound')
    print('Rotation estimate through 7.75 passed')

def spinor(l,z,g,kap,c,s0,mixed,ratio,P2,tail,shift):
    lo=Q('.44')
    d,h,q=1-l,7+l,6+l
    B=Q('1.4')
    C=14/((q+B)*d)**2
    check(lo<l<Q('.6'),'range')
    check((q+B)**2/(h*h*(Q('7.75')+B**2))<Q('.16'),'row bound')
    poly=add(sq([d,1/h]),times(-d*d/7,mul([7,1],[1,Q('.16')])))
    check(min(poly)>=0,'row polynomial')
    check(C*(Q('.25')+(6+B**2)*z)/(1-z) < P2,'X projection')
    gain=g*(2-P2-kap)
    check(6-g/(2*kap)>0,'mean')
    check(5*l+Q(5,6)*l**2<=c,'twistor')
    check(12-10*l-2*l**2+gain>s0,'mixed constant')
    check(Q('6.6')+gain+Q('.45')*g/kap<mixed,'mixed penalty')
    alpha=Q(4,3)
    U=alpha**2*(Q('6.25')+4*c)/(4*(2*alpha-Q('.8'))-alpha**2)
    check(Q('1.771')*(1+U/6)**3<ratio**2,'Sobolev')
    h = coeffs(540500, -6164, 24443, 51223, 14889)
    n = coeffs(540480, -20936, 94935, -75264, -822)
    p = coeffs(0, 17759, -70971, -42519, -16357)
    j = coeffs(0, 3309, 350586, -52445, 6340)
    a, b, L = coeffs(54227, 286862, 968008)
    L += shift
    check(tail>0,"Tail coefficient")
    z = [-1, 0, 0, 0, 1]

    J = add(times(Q(1, 4), add(sq(D(h)), sq(D(n)), sq(D(p)))),
            times(Q(1, 2), sq(D(j, 2))))
    check(J[0] == J[1] == 0, 'Dilation integral at zero')
    k = [v / (Q(i, 2) - Q('.8')) for i, v in enumerate(J)]
    V = add(sq(n), times(-1, sq(h)), sq(j), times(Q(1, 4), k))
    M = add(times(Q('6.25'), sq(h)), times(-6, sq(n)),
            times(-s0, sq(j)), times(mixed, sq(add(j, [0, 0, -b]))),
            mul(add(times(12 * a, p), [L]), z), times(6 * a**2, sq(z)),
            times(c, k), [0] * 6 + [tail*ratio, 0, -tail])
    check_sign(V, 'V')
    check_sign(M, 'M')
    print('Joint projection through',l,'passed')

if __name__=='__main__':
    rotation()
    spinor(*row('.48','.080','1.75','.16','2.592','8.552','13.336',
                '3.391','.8038','1.255','-.00264'))

    y=Q('.484')
    l=Q('.48')
    k=K(l,Q('7.75'))
    gamma=(1+l)*(6+l)
    check(k<Q('31.71') and k/(7*(1-y))<Q('6.25')/y**2,'monotonicity')
    check((Q('.25')+max(0,gamma+k/7-Q('6.25')/y)/100)/(gamma-6)<Q('.073'),'regression')
    print('Regression bound passed')
