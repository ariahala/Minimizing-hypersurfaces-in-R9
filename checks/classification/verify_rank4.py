"""Exact arithmetic check for the case of four plus and four minus signs."""
from pathlib import Path
import numpy as np
from r4c import build, qnum

def check(pencil,weights):
    assert weights.ndim==1 and weights.dtype.kind=='i'
    residual=[qnum(0)]*pencil.idx
    def add(k,entry):
        if not k or not entry:return
        for j,r in entry.q.items():
            residual[j]+=qnum(r)*int(k)
    pos=0
    for v in pencil.ge:
        add(int(weights[pos])**2,v[0])
        pos+=1
    for A in pencil.psd:
        n=len(A)
        v=weights[pos:pos+n*n].reshape(n,n).astype(object)
        pos+=n*n
        assert type(v[0,0]) is int
        for k,a in zip((v@v.T).ravel(),A.ravel()):add(k,a)
    assert pos==len(weights)
    error=sum(map(abs,residual[1:]))
    assert residual[0]+10000*error<0
    return -residual[0]//error if error else 10**20

cells=[['0.06', '0.12', '6e-05', '0.069'],
       ['0.12', '0.18', '6e-05', '0.069'],
       ['0.18', '0.21', '0.03', '0.04'],
       ['0.18', '0.24', '0.04', '0.05'],
       ['0.18', '0.24', '0.05', '0.069'],
       ['0.18', '0.24', '6e-05', '0.03'],
       ['0.21', '0.24', '0.03', '0.04'],
       ['0.24', '0.3', '0.03', '0.05'],
       ['0.24', '0.3', '0.05', '0.069'],
       ['0.24', '0.3', '6e-05', '0.03'],
       ['0.3', '0.5', '6e-05', '0.069'],
       ['0.5', '1.22', '6e-05', '0.069'],
       ['6e-05', '0.06', '6e-05', '0.0498']]

def main():
    boxes=[list(map(qnum,c)) for c in cells]
    # By d > 1.25 z, m < .83 d. It suffices to cover the rectangle
    # in d,m above the lower limits, intersected with m <= .83 d.
    ds=sorted(set([qnum('.00006'),qnum('1.22')]+[x for b in boxes for x in b[:2]]))
    for dl,du in zip(ds,ds[1:]):
        m=qnum('.00006')
        for l,h in sorted([(ml,mu) for a,b,ml,mu in boxes if a<=dl and b>=du]):
            if l<=m:
                m=max(m,h)
        assert m>=min(qnum('.069'),qnum('.83')*du)
    with np.load(Path(__file__).with_name('rank4.npz'),allow_pickle=False) as data:
        for j,(dl,du,ml,mu) in enumerate(boxes):
            assert 0<dl<du and 0<ml<mu and du>=ml
            assert mu<=qnum('.069') and du<=qnum('1.22')
            ratio=check(build(dl,du,ml,mu),data['arr_'+str(j)])
            print('Verified cell',j,'with ratio at least',ratio,flush=True)
    print('Rank four verified.')

if __name__=='__main__':
    main()
