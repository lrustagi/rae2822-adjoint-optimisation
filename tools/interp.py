"""Interpolate a converged coarse SU2 restart to a nested finer C-mesh via index-space (structured) interpolation."""

import sys, struct, numpy as np


def rd(fn):
    f = open(fn, 'rb')
    h = np.frombuffer(f.read(20), '<i4')
    assert h[0] == 535532
    nf, npt = h[1], h[2]
    names = [f.read(33).split(b'\0')[0].decode() for _ in range(nf)]
    d = np.frombuffer(f.read(8 * nf * npt), '<f8').reshape(npt, nf)
    return h, names, d.copy(), f.read()


def wr(fn, h, names, d, tail):
    h = h.copy()
    h[2] = len(d)
    with open(fn, 'wb') as f:
        f.write(h.astype('<i4').tobytes())
        [f.write(n.encode().ljust(33, b'\0')) for n in names]
        f.write(d.astype('<f8').tobytes())
        f.write(tail)


def shape(npt, ratio=(1152, 192, 192)):
    for k in (1, 2, 4, 8):
        n, j, w = [q // k for q in ratio]
        if (n + 1) * (j + 1) - (w + 1) == npt:
            return n + 1, j + 1, w
    raise ValueError(npt)


def ids(N, J, w):
    I = -np.ones((J, N), int)
    c = 0
    for i in range(N):
        if i >= N - 1 - w:
            I[0, i] = I[0, N - 1 - i]
        else:
            I[0, i] = c
            c += 1
    I[1:] = np.arange(c, c + (J - 1) * N).reshape(J - 1, N)
    return I


def refine(src, dst):
    h, n, d, t = rd(src)
    N, J, w = shape(len(d))
    G = d[ids(N, J, w)]
    F = np.zeros((2 * J - 1, 2 * N - 1, d.shape[1]))
    F[::2, ::2] = G
    F[1::2, ::2] = 0.5 * (G[1:] + G[:-1])
    F[:, 1::2] = 0.5 * (F[:, :-1:2] + F[:, 2::2])
    I = ids(2 * N - 1, 2 * J - 1, 2 * w)
    o = np.zeros((I.max() + 1, d.shape[1]))
    o[I.ravel()] = F.reshape(-1, d.shape[1])
    wr(dst, h, n, o, t)
    print(n, len(o))


if __name__ == '__main__':
    refine(*sys.argv[1:3])
