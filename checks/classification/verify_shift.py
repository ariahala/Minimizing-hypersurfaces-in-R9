"""Verify a polynomial bound used in the shifted normal estimate for C15."""
from fractions import Fraction as Q
import verify_c15 as cert

def shifted(x,h,t,plus):
    gp, gm = (1,x*x) if plus else (x*x,1)
    g = gp+gm
    a = (2*x*t+(gp-gm)*h)/6
    p = gp-5*gm
    f = g*h/2-2*a
    b = 1-f*h
    u = g-5*a*a-f*f
    s = 1+4*a*h
    phi = 1-a*h
    j = f+a*b
    current = (phi**2*(10*a*p*h-p*p*h*h/5-8*p/5)+j*j/4
               +4*phi*(2*b*b+h*h*u)*p/5+4*(s+b*b)*u/5)
    y = g-2*a*(f+4*a)+a*a*s
    j1 = 2*u-30*a*a-a*p*h
    j2 = h*a*(4*u-30*a*a-a*p*h)
    return (current-Q('3.710025')*y+12*a*a*s+Q('1.7')*g
            +Q('.2')*j1-Q('3.2')*j2-16*h*(1+Q('1.5')*x*x))


def lines(axis):
    stride = [35,5,1][axis]
    width = cert.DEGREE[axis]+1
    for i in range(0,cert.SIZE,width*stride):
        for j in range(stride):
            yield [i+j+k*stride for k in range(width)]


def root_box(plus):
    net = [shifted(Q(i,8),Q(3*j,6),Q(6*k,4)-3,plus)
           for i,j,k in cert.product(range(9),range(7),range(5))]
    for axis,d in enumerate(cert.DEGREE):
        matrix=cert.transform(d)
        for indices in lines(axis):
            v = [sum(net[k]*c for k,c in zip(indices,row)) for row in matrix]
            for k,t in zip(indices,v):
                net[k] = t
    scale = cert.lcm(*(x.denominator for x in net))
    return [int(x*scale) for x in net]


if __name__=='__main__':
    cert.DEGREE, cert.SIZE = (8,6,4), 9*7*5
    cert.lines, cert.root_box = lines, root_box
    cert.pointwise(False)
    cert.pointwise(True)
