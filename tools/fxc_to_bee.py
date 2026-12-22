#!/usr/bin/env python3
"""
fxc_to_bee.py -- convert the .npz written by Yambo's fxc_export.py into the
binary file read by BEE (kernel 'fxcG' and 'vbar', &kernel fxcg_file).

  python3 fxc_to_bee.py fxc_nqs_allq.npz import.out [--out fxc_bee.bin] [--iq 1]

import.out is the output of BEE's 'import' run of the same crystal: its lines
"a1 = ...", "a2 = ...", "a3 = ..." (bohr) give the cell. The G vectors of the
.npz (Yambo's Cartesian components, units 2 pi/alat per axis) are turned into
Miller indices of that cell; the script stops if they are not integers, i.e. if
the Yambo run used another cell.

--iq: the q-points to keep (1-based, as in the .npz; default 1 = the optical
q -> 0 used by excitons). '--iq all' keeps all of them (trions, later).

Output (stream, little endian):
  'BEEFXC01', int32 ng, int32 nq, int32 iq(nq), int32 mill(3,ng),
  real64 q0(3) (bohr^-1, Cartesian: the optical q of iq = 1, or 0),
  real64 qcrys(3,nq) (units of the reciprocal vectors b_i),
  real64 qpg(ng,nq) (|q+G| as stored by Yambo, bohr^-1; with a Coulomb cutoff
  v(q+G) = 4 pi/qpg^2), complex128 fxc(ng,ng) for each kept q (Fortran order,
  fxc(G,G') in Hartree atomic units).
"""
import argparse
import re
import sys

import numpy as np


def read_cell(path):
    a = {}
    num = r'[-+]?\d+\.\d*(?:[eEdD][-+]?\d+)?'
    for line in open(path):
        m = re.match(r'\s*a([123])\s*=\s*(' + num + r')\s*,\s*(' + num + r')\s*,\s*(' + num + ')', line)
        if m:
            a[int(m.group(1))] = [float(x.replace('d', 'e').replace('D', 'e')) for x in m.groups()[1:]]
    if len(a) != 3:
        sys.exit('could not find the lines a1 =, a2 =, a3 = in ' + path)
    return np.array([a[1], a[2], a[3]])          # rows a_i (bohr)


def map_g(G, qy, iqs, qpg, A):
    """Miller indices of Yambo's G vectors in the cell A (rows a_i, bohr), the
    scale s (bohr^-1 per Yambo unit and axis) and the optical q0 (bohr^-1,
    Cartesian; 0 if iq = 1 is not in the file). Stops if the cells differ."""
    ng = G.shape[0]
    if np.abs(G[0]).max() > 1e-8:
        sys.exit('the first G vector is not G = 0')

    # scale of each Cartesian axis (bohr^-1 per Yambo unit) from |q+G| of the
    # G vectors with a sizeable in-plane part (a slab cutoff changes |q+G| only
    # where |G_par| L/2 is small), at the q with the smallest |q|
    j0 = int(np.argmin(np.linalg.norm(qy, axis=1)))
    sel = np.where(np.hypot(G[:, 0], G[:, 1]) > 0.5)[0]
    if len(sel) < 3:
        sel = np.arange(1, ng)
    M = G[sel] ** 2
    s2, *_ = np.linalg.lstsq(M, qpg[j0, sel] ** 2, rcond=None)
    if np.any(s2[np.abs(G[sel]).max(axis=0) > 1e-8] <= 0):
        sys.exit('cannot determine the units of G from |q+G|')
    s = np.sqrt(np.abs(s2))
    if np.abs(G[:, 2]).max() < 1e-8:
        s[2] = s[0]
    # Miller indices m_i = a_i . G_cart / (2 pi)
    gc = G * s
    m = gc @ A.T / (2 * np.pi)
    # refine the scales so that the indices come out integer (|q+G| has ~7 digits)
    mi = np.rint(m)
    err = np.abs(m - mi).max()
    if err > 0.02:
        sys.exit(f'G vectors are not lattice vectors of this cell (max deviation {err:.3f}): '
                 'was the Yambo run done with another cell?')
    gc_exact = mi @ np.linalg.inv(A.T) * 2 * np.pi    # Cartesian G of the indices
    nz = np.abs(G) > 1e-6
    s = np.array([np.median(gc_exact[nz[:, i], i] / G[nz[:, i], i]) if nz[:, i].any() else s[i]
                  for i in range(3)])
    m = (G * s) @ A.T / (2 * np.pi)
    err = np.abs(m - np.rint(m)).max()
    mi = np.rint(m).astype(np.int32)
    print(f'units of G: {s[0]:.6f} {s[1]:.6f} {s[2]:.6f} bohr^-1; Miller indices integer to {err:.1e}')
    print(f'Miller index range: {mi.min(axis=0)} .. {mi.max(axis=0)}'
          ' (BEE grid n_i must exceed 2 max|m_i|)')
    if len(np.unique(mi, axis=0)) != ng:
        sys.exit('two G vectors have the same Miller indices')

    # check |q+G| of the in-plane shells against the cell
    rel = np.abs(np.linalg.norm(gc_exact[sel] + qy[j0] * s, axis=1) / qpg[j0, sel] - 1).max()
    print(f'|q+G| of the G with |G_par| > 0.5: max relative deviation from the cell {rel:.1e}')

    # optical q of iq = 1: its length in bohr^-1 from |q+G=0| (3D: qpg = q;
    # slab cutoff of height L = |a3|: qpg^2 = q^2/(1 - exp(-q L/2)))
    q0 = np.zeros(3)
    L = np.linalg.norm(A[2])
    if 1 in iqs:
        j1 = int(np.where(iqs == 1)[0][0])
        qd = qy[j1] / max(np.linalg.norm(qy[j1]), 1e-300)
        p0 = qpg[j1, 0]
        cands = {'3D': p0}
        lo, hi = 1e-12, 1.0                     # solve q^2/(1-exp(-qL/2)) = p0^2
        f = lambda q: q * q / (-np.expm1(-q * L / 2)) - p0 * p0
        if f(lo) < 0 < f(hi):
            for _ in range(200):
                mid = 0.5 * (lo + hi)
                lo, hi = (mid, hi) if f(mid) < 0 else (lo, mid)
            cands['slab'] = 0.5 * (lo + hi)
        raw = [np.linalg.norm(qy[j1]), np.linalg.norm(qy[j1] * s)]
        best = None
        for k, v in cands.items():
            for r in raw:
                if abs(v / r - 1) < 0.01:
                    best = (k, v)
        if best is None:
            sys.exit(f'cannot match |q0| ({raw}) with |q+G=0| = {p0:.6e} (3D or slab cutoff, L = {L:.4f})')
        q0 = qd * best[1]
        print(f'optical q (iq = 1): |q0| = {best[1]:.4e} bohr^-1 along {qd}, '
              f'Coulomb: {best[0]}' + (f' (slab, L = {L:.4f} bohr)' if best[0] == 'slab' else ''))

    return mi, s, q0


def main():
    ap = argparse.ArgumentParser(description='Yambo fxc .npz -> BEE fxcg_file')
    ap.add_argument('npz')
    ap.add_argument('import_out')
    ap.add_argument('--out', default='fxc_bee.bin')
    ap.add_argument('--iq', default='1', help="comma list of q (1-based) or 'all'")
    a = ap.parse_args()

    A = read_cell(a.import_out)
    vol = abs(np.linalg.det(A))
    d = np.load(a.npz, allow_pickle=True)
    G = np.asarray(d['G'], float)                 # (ng, 3) Yambo units
    qy = np.asarray(d['q'], float)                # (nq, 3)
    iqs = np.asarray(d['iq'], int)
    qpg = np.asarray(d['qpg'], float)             # (nq, ng)
    ng = G.shape[0]
    print(f'{a.npz}: {ng} G vectors, {len(iqs)} q-points, cell volume {vol:.4f} bohr^3')
    mi, s, q0 = map_g(G, qy, iqs, qpg, A)

    if a.iq == 'all':
        keep = list(range(len(iqs)))
    else:
        want = [int(x) for x in a.iq.split(',')]
        keep = [int(np.where(iqs == w)[0][0]) for w in want if w in iqs]
        if len(keep) != len(want):
            sys.exit(f'--iq {a.iq}: not all of these q are in the file ({list(iqs)})')

    qcrys = (qy[keep] * s) @ A.T / (2 * np.pi)
    fx = d['fxc']
    with open(a.out, 'wb') as o:
        o.write(b'BEEFXC01')
        np.array([ng, len(keep)], '<i4').tofile(o)
        np.array(iqs[keep], '<i4').tofile(o)
        mi.astype('<i4').tofile(o)                       # (ng,3) C order = mill(3,ng) Fortran
        q0.astype('<f8').tofile(o)
        qcrys.astype('<f8').tofile(o)                    # (nq,3) -> qcrys(3,nq)
        qpg[keep].astype('<f8').tofile(o)                # (nq,ng) -> qpg(ng,nq)
        for j in keep:
            # Yambo's vertices are the complex conjugates of BEE's rho_p(G) =
            # <c k|exp(iG.r)|v k>, so BEE needs f^T (= f^* for a Hermitian f).
            # Without it, f(G,G') is applied as f(-G,-G'): no effect with
            # inversion symmetry (Si), wrong without it (WS2: 1s not bound)
            f = np.asarray(fx[j][0], np.complex128).T    # (ng, ng): f[G, G'] (static)
            herm = np.abs(f - f.conj().T).max() / np.abs(f).max()
            print(f'iq = {iqs[j]}: max |f - f^H|/max |f| = {herm:.1e}, '
                  f'alpha = -fxc_00 qpg_0^2 = {-f[0, 0].real * qpg[j, 0] ** 2:.5f}')
            f.T.astype('<c16').tofile(o)                 # Fortran order fxc(G, G')
    print(f'wrote {a.out}')


if __name__ == '__main__':
    main()
