"""Continuation after verifying the scalar gap in Section E.4 with verify82.py."""
from verify_joint import spinor, row, Q, K, check

spinor(*row('.50','.073','2.20','.19','2.70834','8.712','14.023',
            '3.4572','.8045','1.37744','-.00407'))
y=Q('.47')
s=(1-y)/7
sl=(1-Q('.484'))/7
check(Q('16.25')*s/48 < Q('.161')**2, 'coordinate correlation')
check(6*(y-Q('.01'))> Q(5,11)*(Q('6.25')-6*sl+Q('.161')), 'normal bound')
l=Q('.5')
k=K(l,Q('8.2'))
gamma=(1+l)*(6+l)
check(k<Q('32.32') and k/(7*(1-y))<Q('6.25')/y**2,'monotonicity')
check((Q('.25')+max(0,gamma+k/7-Q('6.25')/y)/100)/(gamma-6)<Q('.07'),'regression')
print('Normal and regression checks passed')

check(396*Q('.53')/(35*Q('6.25'))>Q('.959'),'matrix Cauchy')
check(Q('31.25')/Q('70.795')<Q('.442'),'axis bound')
d,r,y=Q(13,18),Q(5,18),Q('.442')
check((d+r/7)**2/((1-y)*d)<Q('1.58') and
      (d+2*r/7)**2/(Q('.99')*d)<Q('1.58'),'kernel projection')
C0=d+r*2*(1-y)/7-Q('.0158')
mu=Q('8.2')
k=Q('30.2')
check((mu+39)**2<12*mu*C0*k,'arbitrary g')
check(k/(7*(1-y))<Q('6.25')/y**2 and Q('9.75')+k/7<Q('6.25')/y,'mean penalty')
print('Squared regression error at most 1/15')
