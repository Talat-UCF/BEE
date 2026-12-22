#!/usr/bin/env python3
"""
check_import.py -- the files of calculation = 'import_yambo' against the Python reader yambo_db.py.

Written by Adolfo Partida, with AI assistance (Claude Code).

  python3 check_import.py SAVE ndb.QP bse_dir w_dir [n_pairs]

Run it in the folder where bee.x wrote its files (binary psi_grid.dat). bse_dir holds the BSE matrix, whose
list of transitions (k, v, c) is used. Compares the GW energies, <c k|exp(iGr)|v k> of n_pairs transitions
(default 12; it opens psi_grid.dat only where needed), the dipoles and W. Each check prints PASS or FAIL.
"""
import sys

import numpy as np

import yambo_db as y

if len(sys.argv) not in (5, 6):
    raise SystemExit(__doc__)
save, qp_file, bse_dir, w_dir = sys.argv[1:5]
n_pairs = int(sys.argv[5]) if len(sys.argv) == 6 else 12
failed = 0


def check(text, value, limit, unit=''):
    global failed
    ok = value < limit                      # a NaN fails
    failed += not ok
    print(f'  {"PASS" if ok else "FAIL"}  {text}: {value:.2e} {unit} (limit {limit:.0e})')


d = y.db1(save)
table = y.transitions(bse_dir)
bands = sorted(set(table[:, 1]) | set(table[:, 2]))

# energies (band_energies.dat has 8 decimals, in BEE's Hartree)
e = np.loadtxt('band_energies.dat')[:, np.array(bands) - 1]
qp = y.qp_energies(d, qp_file)[d['k_ibz']][:, np.array(bands) - 1] * 27.211396
check('GW energies of the BSE bands', np.abs(e - qp).max(), 1e-6, 'eV')

# pair functions from the grid states
with open('psi_grid.dat', 'rb') as f:
    if f.read(8) != b'BEEPSI01':
        raise SystemExit('!!! psi_grid.dat is not binary: use psi_format = binary')
    nk, nb, n1, n2, n3 = (int(i) for i in np.fromfile(f, '<i4', 5))
psi = np.memmap('psi_grid.dat', '<c16', 'r', 28, (nk, nb, n1, n2, n3))
g = y._integer(d, d['G'])
lim = np.array([n1, n2, n3]) // 6
g = g[(np.abs(g) <= lim).all(1)][:400]
orb = y.Orbitals(d, y.wavefunctions(save, d, bands), bands, np.abs(g).max(0) + 2)
diff = 0
for t in np.unique(np.linspace(0, len(table) - 1, n_pairs).astype(int)):
    k, v, c = table[t]
    p = psi[k - 1, c - 1].conj() * psi[k - 1, v - 1] * d['volume']
    rho = np.fft.ifftn(np.roll(p, 1, (0, 1, 2)))[tuple((g % [n1, n2, n3]).T)]      # the grid starts at 1
    diff = max(diff, np.abs(rho - orb.pair(c, k - 1, v, k - 1, g)).max())
check(f'pair functions, {len(g)} G vectors, with phases', diff, 1e-6)

# dipoles, along a general direction
with open('dipole_matrix.dat') as f:
    D = np.array([complex(*map(float, x.strip()[1:-1].split(','))) for x in f])
D = D.reshape(nk, nb, nb, 3)
u = np.array([0.6, 0.7, 0.3])
ref = y.optical_head(d, table, [w_dir, bse_dir], u)
got = np.array([1j * D[k - 1, c - 1, v - 1] @ u for k, v, c in table])
check('dipoles of the transitions (relative)', np.abs(got - ref).max() / np.abs(ref).max(), 1e-6)

# W
w = y.screened_coulomb(d, [bse_dir, w_dir])
with open('W_yambo.bin', 'rb') as f:
    if f.read(8) != b'BEEW0001':
        raise SystemExit('!!! W_yambo.bin is not a file of import_yambo')
    ng, nq, nz = (int(i) for i in np.fromfile(f, '<i4', 3))
    mill = np.fromfile(f, '<i4', 3 * ng).reshape(ng, 3)
    np.fromfile(f, '<f8', 3 * nq)
    qpg = np.fromfile(f, '<f8', ng * nq).reshape(nq, ng)
    np.fromfile(f, '<i4', 11 * nz)
    W = np.fromfile(f, '<c16', ng * ng * nq).reshape(nq, ng, ng).transpose(0, 2, 1)
same = (nq, ng) == w['qpg'].shape and nz == w['nqbz'] and (mill == y._integer(d, w['G'])).all()
print(f'  {"PASS" if same else "FAIL"}  W: {nq} irreducible q, {nz} in the full grid, {ng} G vectors')
failed += not same
if same:
    check('|q+G| (relative)', np.abs(qpg / w['qpg'] - 1).max(), 1e-10)
    check('W(q, G, G\') (relative)', np.abs(W - w['W']).max() / np.abs(W).max(), 1e-10)

print('\nALL CHECKS PASS' if not failed else f'\n{failed} CHECK(S) FAILED')
sys.exit(failed > 0)
