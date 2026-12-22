#!/usr/bin/env python3
"""
check_step1.py -- can BEE read Yambo's files correctly? Compares with numbers Yambo computed itself.

Written by Adolfo Partida, with AI assistance (Claude Code).

  python3 check_step1.py SAVE ndb.QP bse_dir w_dir

Only reads the databases. Each check prints PASS or FAIL; W is written to W_yambo.npz.
"""
import sys

import numpy as np

import yambo_db as y

if len(sys.argv) != 5:
    raise SystemExit(__doc__)
save, qp_file, bse_dir, w_dir = sys.argv[1:]
failed = 0


def check(text, value, limit, unit=''):
    global failed
    ok = value < limit                      # a NaN fails
    failed += not ok
    print(f'  {"PASS" if ok else "FAIL"}  {text}: {value:.2e} {unit} (limit {limit:.0e})')


meV = y.HA2EV * 1000
d = y.db1(save)
table = y.transitions(bse_dir)
sizes = y.block_sizes(d, table)
print(f'{len(d["k"])} irreducible k, {len(d["k_ibz"])} k in the full grid, {len(table)} transitions, '
      f'bands v {np.unique(table[:, 1])} c {np.unique(table[:, 2])}')

print('\n1. BSE matrix')
K = y.bse_kernel(bse_dir, sizes)
E = y.transition_energies(d, table, y.qp_energies(d, qp_file))
lam, A = y.bse_solution(bse_dir)
if len(lam) != len(K):
    raise SystemExit(f'!!! only {len(lam)} of {len(K)} eigenvectors stored: the checks need all')
order = np.argsort(lam)
lam, A = lam[order], A[:, order]
H = np.diag(E) + K
R = (A * lam) @ A.conj().T                  # Yambo's own matrix, from its energies and eigenvectors
off = ~np.eye(len(K), dtype=bool)
check('eigenvectors orthonormal', np.abs(A.conj().T @ A - np.eye(len(K))).max(), 1e-4)
check('matrix elements between different transitions, against Yambo', np.abs(H - R)[off].max() * meV, 0.1, 'meV')
check('diagonal (GW transition energy + kernel), against Yambo', np.abs(np.diag(H - R)).max() * meV, 0.1, 'meV')
mine = np.linalg.eigvalsh(H)
check('all exciton energies, against Yambo', np.abs(mine - lam).max() * meV, 0.1, 'meV')
print(f'  lowest gap {E.min() * y.HA2EV:.4f} eV; largest element between different transitions '
      f'{np.abs(K[off]).max() * meV:.2f} meV')
print('  exciton   from the files    Yambo   (eV)')
for i in range(min(6, len(lam))):
    print(f'  {i + 1:5d}   {mine[i] * y.HA2EV:12.5f} {lam[i] * y.HA2EV:12.5f}')

print('\n2. Screened interaction W')
w = y.screened_coulomb(d, [bse_dir, w_dir])
G, q, W, v = w['G'], w['q'], w['W'], w['v']
nq, ng = len(q), len(G)
print(f'  {nq} irreducible q, {w["nqbz"]} in the full grid, {ng} G vectors')
check('q grid against k grid, number of points', abs(w['nqbz'] - len(d['k_ibz'])), 0.5)
# |q+G| rebuilt from the lattice with the slab formula (cutoff_slab.F), not read; q=G=0 left out
Q = (q[:, None, :] + G[None, :, :]) * 2 * np.pi / d['alat']
par, qz, L = np.hypot(Q[..., 0], Q[..., 1]), Q[..., 2], d['alat'][2] / 2
bare = np.linalg.norm(Q, axis=2)
use = par > 1e-4
mine = bare[use] / np.sqrt(1 - np.exp(-par[use] * L) * np.cos(qz[use] * L))
check('|q+G| with the slab cutoff, rebuilt against stored (relative)',
      np.abs(mine / w['qpg'][use] - 1).max(), 1e-3)
herm = np.abs(W - W.conj().transpose(0, 2, 1)).max() / np.abs(W).max()
check('W Hermitian (relative)', herm, 1e-3)
low = min(np.linalg.eigvalsh((e + e.conj().T) / 2)[0] for e in w['epsm1'])
check('eps^-1 positive (minus its lowest eigenvalue)', -low, 1e-9)
plain = y.screened_coulomb(d, [bse_dir, w_dir], rim_w=False)['W']
print('     iq    |q| (1/bohr)   v(G=0)     W(G=0)   W without RIM-W   (Ha bohr^3)')
for iq in range(nq):
    print(f'  {iq + 1:5d} {np.linalg.norm(Q[iq, 0]):12.5f} {v[iq, 0, 0]:12.3f} {W[iq, 0, 0].real:12.3f} '
          f'{plain[iq, 0, 0].real:12.3f}')
np.savez_compressed('W_yambo.npz', **w, alat=d['alat'], a=d['a'])
print('  written: W_yambo.npz')

print(f'\n{"ALL CHECKS PASS" if not failed else str(failed) + " CHECK(S) FAILED"}')
sys.exit(failed > 0)
