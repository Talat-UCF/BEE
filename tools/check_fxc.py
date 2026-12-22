#!/usr/bin/env python3
"""
check_fxc.py -- the files of calculation = 'fxc_static' against the Python version in yambo_db.py.

Written by Adolfo Partida, with AI assistance (Claude Code).

  python3 check_fxc.py SAVE bse_dir w_dir run_dir [cutoff]

  run_dir   where bee.x wrote pairs.dat, F_kq_W.dat and fxc_bee.bin
  cutoff    fxc_tol of that run (default 1e-6)

Compares the screened term between all pairs, and f_xc through its matrix elements between pairs. f_xc(G, G')
itself is amplified by 1/(smallest singular value) and is only printed. Each check prints PASS or FAIL.
"""
import os
import sys

import numpy as np

import yambo_db as y

if len(sys.argv) not in (5, 6):
    raise SystemExit(__doc__)
save, bse_dir, w_dir, run = sys.argv[1:5]
tol = float(sys.argv[5]) if len(sys.argv) == 6 else 1e-6
failed = 0


def check(text, value, limit, unit=''):
    global failed
    ok = value < limit                      # a NaN fails
    failed += not ok
    print(f'  {"PASS" if ok else "FAIL"}  {text}: {value:.2e} {unit} (limit {limit:.0e})')


# the files of BEE
with open(os.path.join(run, 'fxc_bee.bin'), 'rb') as f:
    if f.read(8) != b'BEEFXC01':
        raise SystemExit('!!! fxc_bee.bin: unknown file')
    ng, nq = (int(i) for i in np.fromfile(f, '<i4', 2))
    np.fromfile(f, '<i4', nq)
    mill = np.fromfile(f, '<i4', 3 * ng).reshape(ng, 3)
    q0 = np.fromfile(f, '<f8', 3)
    np.fromfile(f, '<f8', 3 * nq)
    qpg = np.fromfile(f, '<f8', ng * nq)[:ng]
    fxc = np.fromfile(f, '<c16', ng * ng).reshape(ng, ng)       # read by rows: f_xc in Yambo's convention
pairs = np.loadtxt(os.path.join(run, 'pairs.dat'), skiprows=2, dtype=int, ndmin=2)[:, 1:]
n = len(pairs)
F = np.zeros((n, n), complex)
with open(os.path.join(run, 'F_kq_W.dat')) as f:
    for line in f:
        i, j, z = line.split(None, 2)
        F[int(i) - 1, int(j) - 1] = complex(*map(float, z.strip()[1:-1].split(',')))

# the same in Python, for the pairs in BEE's order
d = y.db1(save)
if sorted(map(tuple, pairs)) != sorted(map(tuple, y.transitions(bse_dir))):
    raise SystemExit('!!! the pairs of BEE are not the transitions of the BSE: other bands?')
w = y.screened_coulomb(d, [bse_dir, w_dir])
ng_x, ng_w = y.bse_cutoffs(bse_dir)
g = y._integer(d, d['G'][:ng])
print(f'{n} pairs, {ng} G vectors in f_xc (BSE exchange: {ng_x}), {ng_w} in W')
same = (mill == g).all() and np.abs(qpg / w['qpg_all'][0, :ng] - 1).max() < 1e-10
print(f'  {"PASS" if same else "FAIL"}  G vectors and |q+G| of fxc_bee.bin')
failed += not same
bands = sorted(set(pairs[:, 1]) | set(pairs[:, 2]))
orb = y.Orbitals(d, y.wavefunctions(save, d, bands), bands, np.abs(g).max(axis=0) + 2)
Kw, = y.screened_matrix(d, orb, pairs, w, ng_w, [w['W']])
nk = len(d['k_ibz'])
Kw_bee = -F * 2 / nk                                            # F has the weight 2/nk taken out
check('screened term of the BSE', np.abs(Kw_bee - Kw).max() * y.HA2EV * 1000, 1e-3, 'meV')

c = 2 / (d['volume'] * nk)
rho = np.array([orb.pair(cc, k - 1, v, k - 1, g) for k, v, cc in pairs])
rho[:, 0] = y.optical_head(d, pairs, [w_dir, bse_dir], q0)
ref, rank, sv = y.nanoquanta(Kw, rho, c, tol)
print(f'  Python: rank {rank} of {n}, smallest singular value kept {sv[rank - 1]:.3e}')
print(f'  f_xc(G, G\'), largest difference / largest element: {np.abs(fxc - ref).max() / np.abs(ref).max():.2e}')
a, b = (c * rho @ x @ rho.conj().T for x in (fxc, ref))
check('f_xc between pairs', np.abs(a - b).max() * y.HA2EV * 1000, 1e-2, 'meV')

print('\nALL CHECKS PASS' if not failed else f'\n{failed} CHECK(S) FAILED')
sys.exit(failed > 0)
