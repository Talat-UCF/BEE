#!/usr/bin/env python3
"""
check_dark.py -- which excitons absorb light, and which ones f_xc cannot see.

Written by Adolfo Partida, with AI assistance (Claude Code).

  python3 check_dark.py run_dir bse_dir [number of excitons to print]

  run_dir   folder of run_bee_fxc.sh (dipole_matrix.dat, band_energies.dat, exciton/)
  bse_dir   Yambo's BSE (ndb.BS_diago_Q1), for its own oscillator strengths

For every exciton S of BEE's BSE, H = E + (F_W + F_vbar) 2/nk, H A_S = E_S A_S:
  strength    |sum_p A_S(p) <v|r_j|c>_p|^2, j = x, y, z, in % of the strongest in-plane (x + y) one.
              0 = dark for light with that polarization
  Yambo       |residual|^2 of Yambo's BSE (its field direction, x here), in % of its strongest
              (Kernel files written before the complex conjugate of fxcG, vbar and W was corrected in BEE
              need A_S(p)* instead. Both are compared with Yambo and the one that agrees is used.)
  seen        weight of A_S in the space of the pair functions that f_xc keeps. This space is read from
              F_fxcG, which is F_W with the other pair functions projected out. 100 % = f_xc acts on the
              whole exciton, 0 % = f_xc does not act on it at all.
  closest TDDFT exciton: the one with the largest |<A_TDDFT|A_S>|^2, given in %
Only reads files; needs yambo_db.py next to it.
"""
import os
import sys

import numpy as np

import yambo_db as y

if len(sys.argv) not in (3, 4):
    raise SystemExit(__doc__)
run, bse_dir = sys.argv[1:3]
show = int(sys.argv[3]) if len(sys.argv) == 4 else 20
HA = 27.211396                                    # Hartree in eV, as in BEE


def kernel(name, n):
    f = np.zeros((n, n), complex)
    with open(os.path.join(run, 'exciton', f'F_kq_{name}.dat')) as file:
        for line in file:
            i, j, z = line.split(None, 2)
            f[int(i) - 1, int(j) - 1] = complex(*map(float, z.strip()[1:-1].split(',')))
    return f


with open(os.path.join(run, 'exciton', 'pairs.dat')) as f:
    f.readline()
    n, nk, *_, nb = (int(x) for x in f.readline().split()[:7])
    pairs = np.array([[int(x) for x in line.split()[1:]] for line in f])
e = np.loadtxt(os.path.join(run, 'band_energies.dat'))
with open(os.path.join(run, 'dipole_matrix.dat')) as f:
    D = np.array([complex(*map(float, x.strip()[1:-1].split(','))) for x in f]).reshape(nk, nb, nb, 3)
d = np.array([D[k - 1, v - 1, c - 1] for k, v, c in pairs])                    # <v|r|c>
E = np.array([e[k - 1, c - 1] - e[k - 1, v - 1] for k, v, c in pairs]) / HA
W, V, X = (kernel(s, n) * 2 / nk for s in ('W', 'vbar', 'fxcG'))

ev, A = np.linalg.eigh(np.diag(E) + W + V)
et, T = np.linalg.eigh(np.diag(E) + X + V)

# the space on which f_xc acts
x, Z = np.linalg.eigh((X + X.conj().T) / 2)
order = np.argsort(-np.abs(x))
x, Z = np.abs(x[order]) / np.abs(x).max(), Z[:, order]
gap = x[:-1] / np.maximum(x[1:], 1e-300)
r = int(np.argmax(gap)) + 1 if gap.max() > 1e4 else n           # a clear gap, or all are kept
print(f'{n} pairs. f_xc acts on {r} combinations of them (last one kept {x[r - 1]:.1e}'
      + (f', next {x[r]:.1e})' if r < n else ')'))
seen = (np.abs(Z[:, :r].conj().T @ A) ** 2).sum(0)
over = np.abs(T.conj().T @ A) ** 2                              # (TDDFT, BSE)

# Yambo
p = y._find(bse_dir, 'ndb.BS_diago_Q1')
ey = y._cplx(y._get(p, 'BS_Energies')).real.ravel() * y.HA2EV
o = np.argsort(ey)
res = np.abs(y._cplx(y._get(p, 'BS_right_Residuals')).ravel()[o]) ** 2
if len(ey) != n or np.abs(ey[o] - ev * HA).max() > 1e-2:
    raise SystemExit('!!! the excitons of BEE and Yambo do not correspond')



def spectrum(s):
    """Absorption with a 5 meV Gaussian, so that nearly equal energies count together; maximum 1."""
    w = np.linspace(ev[0] * HA - 0.05, ev[-1] * HA + 0.05, 4000)
    a = np.exp(-0.5 * ((w[:, None] - ev * HA) / 0.005) ** 2) @ s
    return a / a.max()


best = {}
for old, name in ((False, 'corrected'), (True, 'old')):
    s, t = (np.abs((a.conj() if old else a).T @ d) ** 2 for a in (A, T))
    best[100 * np.abs(spectrum(s[:, 0]) - spectrum(res)).max()] = name, s, t
print('absorption along x, BEE against Yambo, largest difference:',
      ', '.join(f'{v[0]} convention {k:.2e} %' for k, v in best.items()))
agree = min(best)
name, strength, st = best[agree]
print(f'the kernel files have the {name} convention')
top = (strength[:, 0] + strength[:, 1]).max()
print(f'{"PASS" if agree < 0.5 else "FAIL"}  absorption along x agrees with Yambo: {agree:.2e} % (limit 0.5)')
print('\nBSE excitons               strength (% of the strongest)      Yambo     seen by    closest TDDFT exciton')
print('  no.    eV              x          y          z                (%)     f_xc (%)   no.    eV       overlap (%)')
for i in range(min(show, n)):
    s, j = 100 * strength[i] / top, int(over[:, i].argmax())
    print(f'  {i + 1:3d} {ev[i] * HA:10.6f}   {s[0]:10.5f} {s[1]:10.5f} {s[2]:10.5f}    {100 * res[i] / res.max():10.5f}   {100 * seen[i]:9.4f}'
          f'   {j + 1:3d} {et[j] * HA:10.6f} {100 * over[j, i]:8.2f}')
print('\nTDDFT excitons with f_xc')
for i in range(min(show, n)):
    s = 100 * st[i] / top
    print(f'  {i + 1:3d} {et[i] * HA:10.6f}   {s[0]:10.5f} {s[1]:10.5f} {s[2]:10.5f}')
print('\nTotal in-plane strength, all excitons, TDDFT / BSE:', f'{st[:, :2].sum() / strength[:, :2].sum():.6f}')
