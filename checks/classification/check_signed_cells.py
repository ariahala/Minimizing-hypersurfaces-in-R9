"""Exact interval coverage and integer Gram certificates for signed slopes."""
from fractions import Fraction as Q
from pathlib import Path

import numpy as np


def check(pencil, weights):
    """Evaluate the certificate with Python integers and rational numbers."""
    if not __debug__:
        raise RuntimeError("Run Python with assertions enabled.")
    assert weights.ndim == 1 and weights.dtype.kind == 'i'
    residual = [Q(0)] * pencil.idx

    def add(k, entry):
        if not entry or not k:
            return
        assert type(k) is int
        for j, value in entry.q.items():
            assert 0 <= j < len(residual)
            assert type(value) in (int, Q)
            residual[j] += value * k

    pos = 0
    for v in pencil.ge:
        add(int(weights[pos])**2, v[0])
        pos += 1
    for A in pencil.psd:
        n = len(A)
        assert A.shape == (n, n, 1)
        factor = weights[pos:pos+n*n].reshape(n, n).astype(object)
        pos += n*n
        assert type(factor[0, 0]) is int
        for k, entry in zip((factor @ factor.T).ravel(), A.ravel()):
            add(k, entry)
    assert pos == len(weights)
    error = sum(map(abs, residual[1:]), Q(0))
    assert residual[0] + 10000*error < 0
    return -residual[0]//error if error else 10**20


def uncovered(boxes, xupper, xlower='0.00006', mlower='0.00006', mupper='0.069'):
    """Check x and p/x slabs by merging intervals in m, stopping at m=x."""
    xlower, xupper, mlower, mupper = map(Q, (xlower, xupper, mlower, mupper))
    assert 0 < mlower <= xlower < xupper and mlower < mupper
    xs = {xlower, xupper}
    rs = {Q(0), Q(1)}
    for xl, xu, ml, mu, rl, ru in boxes:
        assert xlower <= xl < xu <= xupper
        assert mlower <= ml < mu <= mupper and ml <= xu
        assert 0 <= rl < ru <= 1
        xs.update((xl, xu))
        rs.update((rl, ru))
    xs, rs = sorted(xs), sorted(rs)
    for xl, xu in zip(xs, xs[1:]):
        top = min(mupper, xu)
        for rl, ru in zip(rs, rs[1:]):
            at = mlower
            spans = [(c, d) for a, b, c, d, e, f in boxes
                     if a <= xl and b >= xu and e <= rl and f >= ru]
            for lo, hi in sorted(spans):
                if at >= top:
                    break
                if at < lo:
                    yield xl, xu, at, min(top, lo), rl, ru
                at = max(at, hi)
            if at < top:
                yield xl, xu, at, top, rl, ru


def verify(cells, build, archive, xupper, **domain):
    """Cell rows give six rational bounds followed by any assembly parameters."""
    if not __debug__:
        raise RuntimeError("Run Python with assertions enabled.")
    boxes = [tuple(map(Q, row[:6])) for row in cells]
    missing = list(uncovered(boxes, xupper, **domain))
    assert not missing, missing
    with np.load(Path(archive), allow_pickle=False) as data:
        assert len(data.files) == len(cells)
        for i, (row, bounds) in enumerate(zip(cells, boxes)):
            pencil = build(*bounds, *row[6:])
            ratio = check(pencil, data['arr_' + str(i)])
            print('Verified cell', i, 'with ratio at least', ratio, flush=True)
    print('Verified all', len(cells), 'cells and coverage.')
