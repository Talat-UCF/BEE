#!/usr/bin/env python3
"""
check_step2.py -- are W and the pair functions right? Rebuilds Yambo's BSE matrix from the
wavefunctions and W, and compares it with the stored one, element by element.

Written by Adolfo Partida, with AI assistance (Claude Code).

  python3 check_step2.py SAVE ndb.QP bse_dir w_dir

    K(vck, v'c'k') =  2/(V N_k) sum_{G /= 0} rho_cv,k(G) v(G) rho_c'v',k'(G)*                (exchange)
                    - 1/(V N_k) sum_GG' rho_cc'(q+G) W_GG'(q) rho_vv'(q+G')*,  q = k - k'     (screened)

Only reads the databases. Each check prints PASS or FAIL.
"""
import sys
import time

import numpy as np

import yambo_db as y

if len(sys.argv) != 5:
    raise SystemExit(__doc__)
save, qp_file, bse_dir, w_dir = sys.argv[1:]
failed = 0
meV = y.HA2EV * 1000


def check(text, value, limit, unit=''):
    global failed
    ok = value < limit                      # a NaN fails
    failed += not ok
    print(f'  {"PASS" if ok else "FAIL"}  {text}: {value:.2e} {unit} (limit {limit:.0e})')


t0 = time.time()
d = y.db1(save)
table = y.transitions(bse_dir)
stored = y.bse_kernel(bse_dir, y.block_sizes(d, table))
E = y.transition_energies(d, table, y.qp_energies(d, qp_file))
w = y.screened_coulomb(d, [bse_dir, w_dir])
ng_x, ng_w = y.bse_cutoffs(bse_dir)
print(f'{len(table)} transitions, {len(d["k_ibz"])} k; G vectors: exchange {ng_x}, W {ng_w} of {len(w["G"])}')
if ng_w > len(w['G']):
    raise SystemExit('!!! the BSE uses more G vectors than ndb.em1s holds')

print('\n1. Wavefunctions and pair functions')
bands = sorted(set(table[:, 1]) | set(table[:, 2]))
wf = y.wavefunctions(save, d, bands)
S = max(np.abs(c.conj() @ c.T - np.eye(len(bands))).max() for c, _ in wf)
check('wavefunctions orthonormal', S, 1e-4)
g_max = np.abs(y._integer(d, d['G'][:max(ng_x, ng_w)])).max(axis=0) + 2
orb = y.Orbitals(d, wf, bands, g_max)
print(f'  real-space grid {orb.grid}')

print('\n2. The BSE matrix from the wavefunctions, v and W, against Yambo')
Kx = y.exchange_matrix(d, orb, table, w['qpg_all'][0], ng_x)
one = np.eye(len(w['G']))
wrong = {'W without its elements between different G': w['W'] * one,
         'bare v instead of W': w['v'] * one,
         'W without the RIM-W average': y.screened_coulomb(d, [bse_dir, w_dir], rim_w=False)['W']}
Kw, *K_wrong = y.screened_matrix(d, orb, table, w, ng_w, [w['W'], *wrong.values()], progress=True)
K = Kx - Kw
off = ~np.eye(len(K), dtype=bool)
size = np.abs(stored[off]).max()
print(f'  largest elements (meV): exchange {np.abs(Kx).max() * meV:.3f}, screened {np.abs(Kw).max() * meV:.3f}')
check('sizes of the elements, largest difference', np.abs(np.abs(K) - np.abs(stored)).max() * meV, 0.1, 'meV')
check('elements with their phases, largest difference', np.abs(K - stored).max() * meV, 0.1, 'meV')
check('the same, relative to the largest element off the diagonal', np.abs(K - stored)[off].max() / size, 1e-2)
lam = np.sort(y.bse_solution(bse_dir)[0])
mine = np.linalg.eigvalsh(np.diag(E) + K)
check('all exciton energies, against Yambo', np.abs(mine - lam).max() * meV, 0.1, 'meV')
print('  exciton   rebuilt    Yambo   (eV)')
for i in range(min(6, len(lam))):
    print(f'  {i + 1:5d}   {mine[i] * y.HA2EV:12.6f} {lam[i] * y.HA2EV:12.6f}')

print('\n3. Would a wrong W be noticed? (each change must make the matrix disagree)')
for text, x in zip(wrong, K_wrong):
    bad = np.abs(Kx - x - stored).max() * meV
    failed += not bad > 1
    print(f'  {"PASS" if bad > 1 else "FAIL"}  {text}: largest difference {bad:.2f} meV')

np.savez_compressed('K_rebuilt.npz', exchange=Kx, screened=Kw, table=table)
print(f'  written: K_rebuilt.npz ({time.time() - t0:.0f} s)')
print(f'\n{"ALL CHECKS PASS" if not failed else str(failed) + " CHECK(S) FAILED"}')
sys.exit(failed > 0)
