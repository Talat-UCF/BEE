#!/usr/bin/env python3
"""
poles_to_bee.py -- frequency-dependent (pole-form) f_xc for BEE, from the BSE
dump of a Yambo run (yambo-fxc, YAMBO_CHI_PROTO_DUMP in a BSEChiOut= "nqs-res"
TDA export at q -> 0).

  python3 poles_to_bee.py wpart.bin fxc.npz import.out [--ngp 19] [--npoles 8]
                          [--w0 auto | <eV>] [--window 0.3] [--out fxc_pole.bin]

wpart.bin   the dump (transitions, vertices, BSE matrix and its W part)
fxc.npz     fxc_export.py output of the same run (G vectors and |q+G|)
import.out  BEE 'import' output of the same QE save (the cell a1, a2, a3)

Theory (Hartree; t = transitions of the dump, G = the first ngp in-plane G):
  B(G,t)  = s_t v_t(G)                      vertices (s_t^2 = occupation factor)
  chi0(w) = c B (w - E)^-1 B^H              independent transitions
  P(w)    = c B (w - E - W)^-1 B^H          exchange-free BSE response
  f(w)    = chi0(w)^-1 - P(w)^-1            the kernel that makes TDDFT = BSE
Below the gap chi0 is smooth; P(w)^-1 has poles where an eigenvalue mu(w) of
P(w) crosses zero (w = wbar_n, null vector x_n; mu' < 0 there), so
  f(w) = f_bg + sum_n u_n u_n^H / (w - wbar_n),   u_n = x_n / sqrt|mu_n'|
with f_bg = f(w0) - sum_n u_n u_n^H/(w0 - wbar_n) frozen at w0. TDA Casida with
the exchange X and K = c B^H f B is then the linear Hermitian problem
  [[E + X + c B^H f_bg B, C], [C^H, diag(wbar)]] (A, y) = w (A, y),
  C = sqrt(c) B^H u.
w0 'auto': the lowest bright state of that problem, found self-consistently.
The matrices are built with the symmetrised vertices D B (D = sqrt(4 pi)/|q+G|,
finite at G = 0) and turned back with f = D fs D, u = D xs.

The script checks the pole form against the BSE of the dump (lowest bright
states: energy and strength) before it writes anything.

Output: a BEEFXC01 file (as tools/fxc_to_bee.py) with f_bg on the ngp G, for
BEE's kernel 'fxcG', followed by the pole section for kernel 'poles':
  'POLES001', int32 npole, real64 wbar(npole) (Hartree),
  complex128 w(ng,npole) (Fortran order).
BEE's pair densities are the complex conjugates of Yambo's vertices, so the file
holds f_bg^T and w = conj(u) (see fxc_to_bee.py).
Pole energies belong to the energies of the Yambo run: use the same QE save and
no scissor in BEE.
"""
import argparse
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fxc_to_bee import read_cell, map_g          # noqa: E402

HA2EV = 27.211386245988


def read_dump(path):
    """The dump of K_Chi_export.F (stream, Fortran order), energies in Hartree."""
    with open(path, 'rb') as fh:
        n, nh, ng, ns = (int(x) for x in np.fromfile(fh, np.int32, 4))
        c = float(np.fromfile(fh, np.float64, 1)[0])
        E = np.fromfile(fh, np.float64, nh)
        s = np.fromfile(fh, np.complex128, nh)
        dip = np.fromfile(fh, np.complex128, nh)
        d = np.fromfile(fh, np.complex128, ng)
        np.fromfile(fh, np.int32, ns)                       # G set of the static export
        np.fromfile(fh, np.int32, nh * 5)                   # transition table
        g = np.fromfile(fh, np.float64, ng * 3).reshape(3, ng).T
        v = np.fromfile(fh, np.complex128, ng * nh).reshape(nh, ng).T      # (G, t)
        H0 = np.fromfile(fh, np.complex128, nh * nh).reshape(nh, nh).T
        W = np.fromfile(fh, np.complex128, nh * nh).reshape(nh, nh).T
        if len(W) != nh or fh.read(1):
            sys.exit(f'{path}: size does not match its header')
    if n != nh:
        sys.exit(f'{path}: a TDA (resonant) dump is needed, this one has coupling rows')
    X = H0 - np.diag(E) - W
    for name, M in (('BSE matrix', H0), ('W part', W)):
        if abs(M - M.conj().T).max() > 1e-8 * abs(M).max():
            sys.exit(f'{path}: the {name} is not Hermitian')
    return dict(n=n, c=c, E=E, s=s, dip=dip, d=d, g=g, v=v, H0=H0, W=W, X=X)


def eig_states(H, dip, s):
    """Eigenvalues, eigenvectors and strengths |sum_t conj(dip_t) s_t A_t|^2."""
    e, A = np.linalg.eigh(H)
    return e, A, abs((np.conj(dip) * s) @ A) ** 2


def bright(e, f, nb=4, thr=0.01):
    i = np.flatnonzero(f > thr * f.max())[:nb]
    return e[i], f[i]


def main():
    ap = argparse.ArgumentParser(description='pole-form f_xc for BEE from a Yambo BSE dump')
    ap.add_argument('dump')
    ap.add_argument('npz')
    ap.add_argument('import_out')
    ap.add_argument('--ngp', type=int, default=19, help='in-plane G of f (closed stars: 7, 13, 19, 31, 37)')
    ap.add_argument('--npoles', type=int, default=8, help='poles kept (the strongest below the gap)')
    ap.add_argument('--w0', default='auto', help="'auto' (self-consistent) or the frequency in eV")
    ap.add_argument('--window', type=float, default=0.3, help='search zeros of P up to gap + window (eV)')
    ap.add_argument('--out', default='fxc_pole.bin')
    a = ap.parse_args()

    D = read_dump(a.dump)
    n, c, E = D['n'], D['c'], D['E']
    gap = E.min()
    print(f'{a.dump}: {n} transitions, {len(D["d"])} G, gap {gap * HA2EV:.4f} eV')

    # ---- the first ngp in-plane G (the dump lists G by shells of |G|)
    inpl = np.flatnonzero(abs(D['g'][:, 2]) < 1e-6)
    if inpl[0] != 0:
        sys.exit('the first G of the dump is not G = 0')
    if a.ngp > len(inpl):
        sys.exit(f'--ngp {a.ngp}: the dump has only {len(inpl)} in-plane G')
    gl = D['g'][inpl]
    nrm = np.round(np.linalg.norm(gl, axis=1), 6)
    closed = [k for k in range(1, len(inpl) + 1) if k == len(inpl) or nrm[k] > nrm[k - 1]]
    if a.ngp not in closed:
        sys.exit(f'--ngp {a.ngp} cuts a star of G; closed sizes: {closed}')
    sel = inpl[:a.ngp]
    Dg = D['d'][sel]                                   # sqrt(4 pi)/|q+G|
    B = D['v'][sel] * D['s'][None, :]                  # (g, t)
    Bs = Dg[:, None] * B                               # symmetrised, finite at G = 0

    # ---- exchange-free BSE response and bubble on these G
    ew, Aw = np.linalg.eigh(np.diag(E) + D['W'])
    av = Bs @ Aw

    def P(w):
        return c * (av / (w - ew)[None, :]) @ av.conj().T

    def chi0(w):
        return c * (Bs / (w - E)[None, :]) @ Bs.conj().T

    def fs(w):                                         # symmetrised exact kernel
        return np.linalg.inv(chi0(w)) - np.linalg.inv(P(w))

    def npos(w):
        return int((np.linalg.eigvalsh(P(w)) > 0).sum())

    # ---- zeros of P: the eigenvalues of P fall between consecutive poles e_l,
    # so the number of positive ones drops by one at each zero (bisection)
    top = gap + a.window / HA2EV
    zeros = []

    def bisect(lo, hi, nlo, nhi):
        if nlo == nhi:
            return
        if hi - lo < 1e-12:
            zeros.extend([0.5 * (lo + hi)] * (nlo - nhi))
            return
        mid = 0.5 * (lo + hi)
        nm = npos(mid)
        bisect(lo, mid, nlo, nm)
        bisect(mid, hi, nm, nhi)

    poles_e = ew[ew < top]
    for l in range(len(poles_e) - 1):
        lo, hi = poles_e[l], poles_e[l + 1]
        if hi - lo < 1e-9:
            continue
        eps = 1e-9 * max(1.0, hi - lo)
        bisect(lo + eps, hi - eps, npos(lo + eps), npos(hi - eps))
    zeros = np.array(sorted(zeros))
    if len(zeros) == 0:
        sys.exit('P has no zeros below gap + window: no poles')

    wb, U, wt = [], [], []
    for w in zeros:
        mu, x = np.linalg.eigh(P(w))
        k = int(np.argmin(abs(mu)))
        xk = x[:, k]
        dmu = -c * float((abs(xk.conj() @ av) ** 2 / (w - ew) ** 2).sum())
        u = xk / np.sqrt(abs(dmu))                       # symmetrised residue vector
        wb.append(w)
        U.append(u)
        wt.append(np.linalg.norm(np.sqrt(c) * (Bs.conj().T @ u)) ** 2)
    wb, U, wt = np.array(wb), np.array(U).T, np.array(wt)
    below = np.flatnonzero(wb < gap)
    print(f'zeros of P below gap + {a.window} eV: {len(wb)}, below the gap: {len(below)}')
    if a.npoles > len(below):
        print(f'  only {len(below)} poles below the gap: --npoles {a.npoles} -> {len(below)}')
    keep = np.sort(below[np.argsort(-wt[below])][:min(a.npoles, len(below))])
    wb, U = wb[keep], U[:, keep]
    C = np.sqrt(c) * (Bs.conj().T @ U)                   # (t, npole)
    npole = len(wb)
    print('poles kept (eV): ' + ' '.join(f'{w * HA2EV:.4f}' for w in wb))

    # ---- Casida with the pole form; w0 self-consistent on the lowest bright state
    X = D['X']

    def model(w0):
        Kbg = c * Bs.conj().T @ fs(w0) @ Bs - (C / (w0 - wb)[None, :]) @ C.conj().T
        Kbg = 0.5 * (Kbg + Kbg.conj().T)
        H = np.zeros((n + npole, n + npole), complex)
        H[:n, :n] = np.diag(E) + X + Kbg
        H[:n, n:] = C
        H[n:, :n] = C.conj().T
        H[n:, n:] = np.diag(wb)
        e, A, f = eig_states(H, np.concatenate([D['dip'], np.zeros(npole)]),
                             np.concatenate([D['s'], np.ones(npole)]))
        return e, f

    eB, _, fB = eig_states(D['H0'], D['dip'], D['s'])
    e1B = bright(eB, fB)[0][0]
    if a.w0 == 'auto':
        w0 = e1B
        g0 = None
        for it in range(30):
            e, f = model(w0)
            gw = bright(e, f)[0][0] - w0
            print(f'  w0 = {w0 * HA2EV:.6f} eV: lowest bright - w0 = {gw * HA2EV:+.2e} eV')
            if abs(gw) < 1e-9:
                break
            if g0 is None:
                wn = w0 + gw
            else:
                wn = w0 - gw * (w0 - w_prev) / (gw - g0)
            w_prev, g0, w0 = w0, gw, wn
        else:
            sys.exit('w0 did not converge')
    else:
        w0 = float(a.w0) / HA2EV
    if any(abs(w0 - wb) < 1e-6):
        sys.exit('w0 is on a pole of f: choose another --w0')

    e, f = model(w0)
    em, fm = bright(e, f)
    eb, fb = bright(eB, fB)
    print('lowest bright states, E (eV) and strength / BSE lowest bright:')
    print('  BSE of the dump  ' + '  '.join(f'{x * HA2EV:.4f} ({y / fb[0]:.2f})' for x, y in zip(eb, fb)))
    print('  pole form        ' + '  '.join(f'{x * HA2EV:.4f} ({y / fb[0]:.2f})' for x, y in zip(em, fm)))
    print(f'  w0 = {w0 * HA2EV:.6f} eV, {npole} poles on {a.ngp} G; 1s difference '
          f'{(em[0] - eb[0]) * 1000 * HA2EV:+.2f} meV')

    # ---- back to plain kernels: f = D fs D, u = D us
    fbg_s = fs(w0) - (U / (w0 - wb)[None, :]) @ U.conj().T
    fbg = Dg[:, None] * fbg_s * Dg[None, :]
    fbg = 0.5 * (fbg + fbg.conj().T)
    u = Dg[:, None] * U

    # ---- G vectors: Miller indices and |q+G| from the npz of the same run
    A = read_cell(a.import_out)
    z = np.load(a.npz, allow_pickle=True)
    G = np.asarray(z['G'], float)
    qy = np.asarray(z['q'], float)
    iqs = np.asarray(z['iq'], int)
    qpg = np.asarray(z['qpg'], float)
    if 1 not in iqs:
        sys.exit(f'{a.npz} has no iq = 1 (q -> 0)')
    j1 = int(np.where(iqs == 1)[0][0])
    mi, s, q0 = map_g(G, qy, iqs, qpg, A)
    idx = []
    for gg in D['g'][sel]:
        k = np.flatnonzero(abs(G - gg).max(axis=1) < 1e-6)
        if len(k) != 1:
            sys.exit(f'G vector {gg} of the dump is not (once) in {a.npz}: another run?')
        idx.append(int(k[0]))
    idx = np.array(idx)
    rel = abs(np.sqrt(4 * np.pi) / qpg[j1, idx[1:]] - abs(Dg[1:])).max() / abs(Dg[1:]).max()
    if rel > 1e-6:
        sys.exit(f'|q+G| of {a.npz} and of the dump differ ({rel:.1e}): another run?')
    qcrys = (qy[j1] * s) @ A.T / (2 * np.pi)

    with open(a.out, 'wb') as o:
        o.write(b'BEEFXC01')
        np.array([a.ngp, 1], '<i4').tofile(o)
        np.array([1], '<i4').tofile(o)
        mi[idx].astype('<i4').tofile(o)                  # mill(3,ng)
        q0.astype('<f8').tofile(o)
        qcrys.astype('<f8').tofile(o)
        qpg[j1, idx].astype('<f8').tofile(o)
        fbg.astype('<c16').tofile(o)                     # read by Fortran as f_bg^T
        o.write(b'POLES001')
        np.array([npole], '<i4').tofile(o)
        wb.astype('<f8').tofile(o)
        np.conj(u).T.astype('<c16').tofile(o)            # w(ng,npole) = conj(u)
    print(f'wrote {a.out}: f_bg ({a.ngp} G, max |f_bg| = {abs(fbg).max():.3e}) and {npole} poles')


if __name__ == '__main__':
    main()
