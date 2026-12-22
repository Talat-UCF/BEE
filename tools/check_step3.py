#!/usr/bin/env python3
"""
check_step3.py -- the static Nanoquanta f_xc(G, G') from Yambo's files, and whether TDDFT with it gives
back the excitons of the BSE. Compared with the same kernel made inside yambo-fxc (BSEChiOut= "nqs-res").

Written by Adolfo Partida, with AI assistance (Claude Code).

  python3 check_step3.py SAVE ndb.QP bse_dir w_dir chi_dir casida_dir [cutoff]

  chi_dir      holds ndb.Chi (yambo-fxc's kernel)
  casida_dir   holds ndb.BS_diago_Q1 of the Yambo run that used that kernel
  cutoff       singular values kept, relative to the largest: the BSEChiNqsTol of that kernel (default 1e-6)

    c sum_GG' rho_t(G) f_xc(G, G') rho_t'(G')* = -W_tt',   rho_t(G) = <c k|exp(iGr)|v k>,  c = 2/(V N_k)

W_tt' is the screened term of the BSE matrix, as in check_step2.py. TDDFT (Casida, Tamm-Dancoff) then has
the matrix E + exchange + (left side). Only reads the databases. Writes fxc_static.npz, in the layout of
fxc_export.py. Each check prints PASS or FAIL.
"""
import sys
import time

import numpy as np

import yambo_db as y

TOL = float(sys.argv.pop()) if len(sys.argv) == 8 else 1e-6

if len(sys.argv) != 7:
    raise SystemExit(__doc__)
save, qp_file, bse_dir, w_dir, chi_dir, cas_dir = sys.argv[1:]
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
chi = y.yambo_kernel(chi_dir)
ng = len(chi['G'])
if ng != ng_x or np.abs(chi['G'] - d['G'][:ng]).max() > 1e-5:
    raise SystemExit(f'!!! ndb.Chi has {ng} G vectors, the exchange of the BSE {ng_x}: they must be the same')
print(f'{len(table)} transitions, {ng} G vectors in f_xc')

print('\n1. The BSE matrix (as in step 2)')
bands = sorted(set(table[:, 1]) | set(table[:, 2]))
g = y._integer(d, d['G'][:ng])
orb = y.Orbitals(d, y.wavefunctions(save, d, bands), bands, np.abs(g).max(axis=0) + 2)
Kx = y.exchange_matrix(d, orb, table, w['qpg_all'][0], ng)
Kw, = y.screened_matrix(d, orb, table, w, ng_w, [w['W']])
check('exchange - screened, against Yambo', np.abs(Kx - Kw - stored).max() * meV, 0.1, 'meV')

print('\n2. f_xc')
c = 2 / (d['volume'] * len(d['k_ibz']))
rho = np.array([orb.pair(cc, k - 1, v, k - 1, g) for k, v, cc in table])
rho[:, 0] = y.optical_head(d, table, [chi_dir, w_dir, bse_dir, cas_dir], chi['q0'])
fxc, rank, sv = y.nanoquanta(Kw, rho, c, TOL)
print(f'  independent pair functions (rank): {rank} of {len(table)}; smallest kept singular value {sv[rank - 1]:.2e}')
near = sv[np.abs(sv / TOL - 1) < 0.2]
if len(near):
    print(f'  NOTE: {len(near)} singular value(s) within 20% of the cutoff {TOL:.0e}: ' + ' '.join(f'{x:.3e}' for x in near)
          + '\n        round-off can make Yambo keep one more or one less')
check('f_xc Hermitian (relative)', np.abs(fxc - fxc.conj().T).max() / np.abs(fxc).max(), 1e-6)


def between_pairs(f):
    """c sum_GG' rho_t(G) f(G, G') rho_t'(G')*"""
    m = c * rho @ f @ rho.conj().T
    return (m + m.conj().T) / 2


Kf = between_pairs(fxc)
missing = np.linalg.norm(Kf + Kw) / np.linalg.norm(Kw)
print(f'  part of the screened term that f_xc misses: {missing:.2e}'
      + ('' if rank == len(table) else '  (rank below the number of transitions: some is lost)'))

print('\n3. Excitons: TDDFT with this f_xc against the BSE')
base = np.diag(E) + Kx
bse = y.bse_energies(bse_dir)
tddft = np.linalg.eigvalsh(base + Kf)
cas = y.bse_energies(cas_dir)
print('  exciton     BSE       TDDFT here   TDDFT Yambo   (eV)')
for i in range(min(6, len(bse))):
    print(f'  {i + 1:5d} {bse[i] * y.HA2EV:12.6f} {tddft[i] * y.HA2EV:12.6f} {cas[i] * y.HA2EV:12.6f}')
diff = np.abs(tddft - bse) * meV
if rank == len(table):
    check('all excitons, TDDFT here against the BSE', diff.max(), 0.1, 'meV')
else:
    print(f'  TDDFT here against the BSE: lowest exciton {diff[0]:.3f} meV, largest of all {diff.max():.3f} meV')

print('\n4. Against the kernel of yambo-fxc')
kind = 'double' if chi['double'] else 'SINGLE'
print(f'  ndb.Chi holds f_xc in {kind} precision')
fy = chi['fxc']
print(f'  f_xc(G, G\'), largest difference / largest element: {np.abs(fxc - fy).max() / np.abs(fy).max():.2e}')
Ky = between_pairs(fy)
rel = np.linalg.norm(Ky - Kf) / np.linalg.norm(Kf)
print(f'  f_xc between pairs (relative): {rel:.2e}')
if rank == len(table):
    print(f'    (Yambo\'s wavefunctions have 7 digits, and the inverse amplifies that: about '
          f'{np.finfo(np.float32).eps / sv[rank - 1]:.0e} is expected)')
diff = np.abs(tddft - cas) * meV
n = min(20, len(diff))
text = f'lowest {n} excitons, TDDFT here against TDDFT in Yambo'
if chi['double']:
    check(text, diff[:n].max(), 1, 'meV')
else:
    print(f'  {text}: {diff[:n].max():.2e} meV (no limit: the file has lost digits)')
print(f'  all {len(diff)} excitons: {diff.max():.2e} meV')

print('\n5. Would a wrong kernel be noticed?')
for text, f in (("f_xc with G and G' swapped", fxc.T), ('no f_xc', 0 * fxc)):
    bad = np.abs(np.linalg.eigvalsh(base + between_pairs(f)) - tddft).max() * meV
    failed += not bad > 10
    print(f'  {"PASS" if bad > 10 else "FAIL"}  {text}: largest exciton shift {bad:.2f} meV')

np.savez('fxc_static.npz', G=d['G'][:ng], q=chi['q0'][None], iq=np.array([1]), qpg=w['qpg_all'][:1, :ng],
         freqs_eV=np.zeros((1, 1), complex), fxc=fxc[None, None])
print(f'  written: fxc_static.npz ({time.time() - t0:.0f} s)')
print(f'\n{"ALL CHECKS PASS" if not failed else str(failed) + " CHECK(S) FAILED"}')
sys.exit(failed > 0)
