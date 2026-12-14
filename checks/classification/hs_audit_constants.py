"""Elementary rational roundings for the projection blocks of r2signed.py."""
from fractions import Fraction as q
u=q('.442');v=1-u
E=q('6.25')
n=q('.00966')
assert q(10,11)*E+u/4 < (6+E)**2/q('.25')*n
assert q('.25')+6*n<q('.31')
assert E*q(5,11)<q('2.85')
# ES X_i² ≤ G_ii ES + ||S-6||₂ ||X_i²-G_ii||₂, EX_i⁴ ≤ G_ii/3.
assert (q('1.32')-E/7)**2 > q('4.32')*(q(1,21)-q(1,49))
assert q('1.32')>E/7
assert (6+E)/7==q('1.75')
assert 7*E==q('43.75')
assert 1/(28*v/7)<q('.449')
assert 1/(q('.138')*7*v)<q('1.86')
assert 1/q('.138') - q('6.58')<q('.67')
assert q('6.58') - 1/q('.169')<q('.67')
assert q('.67')**2*q('.162')/(7*v) < q('.14')**2
assert q('6.58')/49*7/v/10 < q('.169')
assert q('.14')+q('.169') == q('.309')
assert q('6.58')/7==q('.94')
assert q('.94')**2*(1+u*7/v)*q('.449') <q('1.72')**2
assert q(1,28)/16==q(1,448)
print('Projection roundings pass.')
