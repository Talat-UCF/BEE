#!/usr/bin/env python3
"""
make_synthetic.py -- a small synthetic Yambo BSE dump (as written by yambo-fxc
with YAMBO_CHI_PROTO_DUMP), the matching fxc_export.py .npz and a BEE
import.out, for testing tools/poles_to_bee.py without Yambo.

  python3 make_synthetic.py [outdir]

Hexagonal cell (a = 6 bohr, c = 37.8 bohr), 60 transitions, the in-plane G up
to the 19-vector star plus some out-of-plane G. The exchange of the BSE matrix
is built on the same 19 in-plane G (G /= 0) as the pole form, so the pole form
must reproduce the lowest bright BSE state exactly (w0 self-consistent).
"""
import os
import sys

import numpy as np

out = sys.argv[1] if len(sys.argv) > 1 else '.'
rng = np.random.default_rng(7)
a, cz = 6.0, 37.8
A = np.array([[a / 2, -a * np.sqrt(3) / 2, 0.0], [a / 2, a * np.sqrt(3) / 2, 0.0], [0.0, 0.0, cz]])
Bv = 2 * np.pi * np.linalg.inv(A).T                         # rows b_i
mill = [(i, j, k) for i in range(-3, 4) for j in range(-3, 4) for k in (-1, 0, 1)]
Gc = np.array([np.array(m) @ Bv for m in mill])
order = np.lexsort((np.arange(len(Gc)), np.round(np.linalg.norm(Gc, axis=1), 8)))
Gc = Gc[order][:120]
alat = a
Gy = Gc * alat / (2 * np.pi)                                 # "Yambo units"
q0 = np.array([1e-5, 0.0, 0.0])
qpg = np.linalg.norm(Gc + q0, axis=1)
ng = len(Gc)

n = 60
E = 0.07 + 0.03 * np.sort(rng.random(n))                     # Hartree, gap 0.07
c = 1.0 / (1200.0 * 24 * 24)
s = np.full(n, np.sqrt(2.0) + 0j)
# vertices: smooth in t, decaying with |G|; G = 0 row ~ q0 . r
v = (rng.normal(size=(ng, n)) + 1j * rng.normal(size=(ng, n))) / (1 + qpg[:, None] ** 2)
dip = rng.normal(size=n) + 1j * rng.normal(size=n)
v[0] = 1j * q0[0] * np.conj(dip)
d = np.sqrt(4 * np.pi) / qpg + 0j
# W: attractive, Hermitian; X on the first 19 in-plane G (G /= 0)
M = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
W = -0.004 * (M @ M.conj().T) / n
inpl = np.flatnonzero(abs(Gc[:, 2]) < 1e-9)[:19]
Bsub = v[inpl] * s[None, :]
vb = np.zeros(len(inpl))
vb[1:] = 4 * np.pi / qpg[inpl[1:]] ** 2
X = c * Bsub.conj().T @ (vb[:, None] * Bsub)
H0 = np.diag(E) + X + W
H0 = 0.5 * (H0 + H0.conj().T)
W = 0.5 * (W + W.conj().T)

os.makedirs(out, exist_ok=True)
with open(os.path.join(out, 'wpart.bin'), 'wb') as fh:
    np.array([n, n, ng, 3], np.int32).tofile(fh)
    np.array([c]).tofile(fh)
    E.tofile(fh); s.tofile(fh); dip.tofile(fh); d.tofile(fh)
    np.array([1, 2, 3], np.int32).tofile(fh)
    np.ones(n * 5, np.int32).tofile(fh)
    Gy.T.copy().tofile(fh)                                   # (ng,3) Fortran
    v.T.copy().tofile(fh)                                    # (G,t) Fortran
    H0.T.copy().tofile(fh)
    W.T.copy().tofile(fh)
np.savez(os.path.join(out, 'fxc.npz'), G=Gy, q=np.array([q0 * alat / (2 * np.pi)]),
         iq=np.array([1]), qpg=qpg[None, :], freqs_eV=np.array([[0.0]]),
         fxc=np.zeros((1, 1, ng, ng), complex))
with open(os.path.join(out, 'import.out'), 'w') as f:
    for i in range(3):
        f.write(f'   a{i + 1} = ' + ','.join(f'{x:20.12f}' for x in A[i]) + ',\n')
print(f'synthetic dump in {out}: {n} transitions, {ng} G ({len(inpl)} in-plane used for X)')
