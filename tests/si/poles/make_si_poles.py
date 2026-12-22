#!/usr/bin/env python3
"""
make_si_poles.py -- synthetic pole-form f_xc files for the Si test (see kernel.in).

  python3 make_si_poles.py A                 fxc_A.bin: f_bg and 2 poles
  python3 make_si_poles.py B <E1 in Ha>      B/fxc_B.bin: static f_bg + sum_n w_n w_n^H/(E1 - wbar_n)

The arrays are defined as BEE reads them (Fortran fm(G,G'), w(G,n)) on the 7
G vectors 0, +-b1, +-b2, +-b3 of the fcc cell of kernel.in, with q0 = 1e-5
bohr^-1 along x and |q+G| of the 3D Coulomb interaction.
"""
import os
import sys

import numpy as np

A = np.array([[-5.1, 0.0, 5.1], [0.0, 5.1, 5.1], [-5.1, 5.1, 0.0]])
Bv = 2 * np.pi * np.linalg.inv(A).T
mill = np.array([[0, 0, 0], [1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1]])
q0 = np.array([1e-5, 0.0, 0.0])
qpg = np.linalg.norm(mill @ Bv + q0, axis=1)
ng = len(mill)

rng = np.random.default_rng(11)
M = rng.normal(size=(ng, ng)) + 1j * rng.normal(size=(ng, ng))
fm = -0.4 * (M @ M.conj().T) / ng          # attractive background, Hartree bohr^3
fm[0, :] = 0.0
fm[:, 0] = 0.0
wbar = np.array([0.0150, 0.0190])           # Hartree, below the Si pairs (gap 0.0228)
wv = 0.6 * (rng.normal(size=(ng, 2)) + 1j * rng.normal(size=(ng, 2)))
wv[0, :] = 0.0


def write(path, f, poles):
    with open(path, 'wb') as o:
        o.write(b'BEEFXC01')
        np.array([ng, 1], '<i4').tofile(o)
        np.array([1], '<i4').tofile(o)
        mill.astype('<i4').tofile(o)
        q0.astype('<f8').tofile(o)
        np.zeros(3).astype('<f8').tofile(o)
        qpg.astype('<f8').tofile(o)
        f.T.astype('<c16').tofile(o)        # Fortran order fm(G,G')
        if poles:
            o.write(b'POLES001')
            np.array([len(wbar)], '<i4').tofile(o)
            wbar.astype('<f8').tofile(o)
            wv.T.astype('<c16').tofile(o)   # Fortran order w(G,n)


if sys.argv[1] == 'A':
    write('fxc_A.bin', fm, True)
else:
    e1 = float(sys.argv[2])
    fB = fm + (wv / (e1 - wbar)[None, :]) @ wv.conj().T
    os.makedirs('B', exist_ok=True)
    write(os.path.join('B', 'fxc_B.bin'), fB, False)
