"""
yambo_db.py -- read what a Yambo GW/BSE run leaves on disk, for BEE.

Written by Adolfo Partida, with AI assistance (Claude Code).

Everything returned is in Hartree atomic units, double precision, index order [row, column] as in
the equations. (netCDF shows Fortran arrays with the indices reversed: the transposes below undo it.)

    db1(save)                      ns.db1: lattice, symmetries, k, G, KS energies
    qp_energies(d, qp_file)        KS energies plus the GW corrections of ndb.QP
    transitions(bse_dir)           (k_BZ, v, c) of every row of the BSE matrix, in Yambo's order
    transition_energies(d, table)  E_c(k) - E_v(k) of those rows
    bse_kernel(bse_dir, sizes)     the BSE matrix without the transition energies on its diagonal
    bse_solution(bse_dir)          exciton energies and eigenvectors, as Yambo computed them
    screened_coulomb(d, dirs)      W(q, G, G') of every irreducible q, as the BSE uses it
    wavefunctions(save, d, bands)  plane-wave coefficients at the irreducible k
    Orbitals(d, wf, ng_max)        periodic parts u(r) at every k of the full grid, and their
                                   products <i k| exp(i(q+G)r) |j p>, the pair functions
    exchange_matrix, screened_matrix   the two terms of the BSE matrix from pair functions, v and W
    optical_head(d, table, dirs)   <c k| exp(i q0 r) |v k> for the small optical q0, from ndb.dipoles
    nanoquanta(Kw, rho, c, tol)    static f_xc(G, G') from the screened term and the pair functions
    yambo_kernel(chi_dir)          the kernel of an ndb.Chi written by yambo-fxc (BSEChiOut)

Supported: BSE at q = 0, resonant block only, no spin, a serial (1 MPI task) BSE run, the layout
of the WS2 runs. Other cases stop with a message instead of guessing.
Source lines quoted below are those of the yambo-fxc repository.
"""
import glob
import os

import numpy as np
from netCDF4 import Dataset
from scipy.fft import ifftn, next_fast_len

HA2EV = 27.211386245988


def _find(dirs, name):
    """First dirs/name that exists."""
    for d in [dirs] if isinstance(dirs, str) else dirs:
        p = os.path.join(d, name)
        if os.path.exists(p):
            return p
    raise SystemExit(f'!!! {name} not found in {dirs}')


def _get(path, name):
    with Dataset(path) as ds:
        if name not in ds.variables:
            raise SystemExit(f'!!! {path} has no variable {name}')
        return np.ma.filled(ds.variables[name][:]).astype(np.float64)


def _cplx(x):
    return x[..., 0] + 1j * x[..., 1]


# ---------------------------------------------------------------- crystal and energies

def db1(save):
    """ns.db1. k and G are in Yambo's internal units (component i in 2 pi/alat_i)."""
    p = os.path.join(save, 'ns.db1')
    dims = _get(p, 'DIMENSIONS')
    if int(dims[11]) != 1 or int(dims[12]) != 1:
        raise SystemExit('!!! spinors or spin polarization: not supported')
    alat = _get(p, 'LATTICE_PARAMETER')
    a = _get(p, 'LATTICE_VECTORS').T                                 # rows: a_1, a_2, a_3 (bohr)
    sym = _get(p, 'SYMMETRY').transpose(0, 2, 1)                      # (nsym, 3, 3), Cartesian
    d = dict(alat=alat, a=a, volume=abs(np.linalg.det(a)),
             sym=sym * alat[None, :, None] / alat[None, None, :],     # on k, G (setup.F:185)
             G=_get(p, 'G-VECTORS').T, k=_get(p, 'K-POINTS').T,
             E=_get(p, 'EIGENVALUES')[0],                             # (nk, nbands)
             time_rev=int(dims[9]) == 1)                              # io_DB1.F: DIMENSIONS
    d['nstar'], d['k_ibz'], d['k_sym'] = _expand(d, d['k'])
    return d


def _expand(d, pts):
    """The full grid from the irreducible points, in Yambo's order (k_expand.F): point after point,
    and for each one the symmetries that give a new point (new = not equal modulo a G vector)."""
    nstar, ibz, sym = [], [], []
    to_cryst = d['a'] / d['alat']                                     # units 2pi/alat -> b_1, b_2, b_3
    for ik, k in enumerate(pts):
        star = []
        for i, s in enumerate(d['sym']):
            v = to_cryst @ (s @ k)
            if all(np.abs(v - w - np.round(v - w)).max() > 1e-4 for w in star):
                star.append(v)
                ibz.append(ik)
                sym.append(i)
        nstar.append(len(star))
    return np.array(nstar), np.array(ibz), np.array(sym)


def qp_energies(d, qp_file):
    """KS energies plus E_QP - E_KS of ndb.QP. NaN where ndb.QP has no correction."""
    tab = np.rint(_get(qp_file, 'QP_table')).astype(int).T            # band, band, k
    de = _get(qp_file, 'QP_E')[:, 0] - _get(qp_file, 'QP_Eo')
    E = np.full_like(d['E'], np.nan)
    E[tab[:, 2] - 1, tab[:, 0] - 1] = d['E'][tab[:, 2] - 1, tab[:, 0] - 1] + de
    return E


# ---------------------------------------------------------------- BSE matrix

def transitions(bse_dir, iq=1):
    """(n, 3) integers k_BZ, v, c, counted from 1. Needs WRbsWF in the BSE input."""
    t = _get(_find(bse_dir, f'ndb.BS_diago_Q{iq}'), 'BS_TABLE')
    return np.rint(t).astype(int).T[:, :3]


def block_sizes(d, table):
    """Rows per irreducible k: Yambo stores the matrix in blocks (k, k') of irreducible points
    (a serial run has one group of transitions per irreducible k, PARALLEL_Transitions_grouping.F)."""
    ik = d['k_ibz'][table[:, 0] - 1]
    if np.any(np.diff(ik) < 0):
        raise SystemExit('!!! transitions not ordered by irreducible k')
    n = np.bincount(ik, minlength=len(d['k']))
    return n[n > 0]


def transition_energies(d, table, E):
    ik = d['k_ibz'][table[:, 0] - 1]
    e = E[ik, table[:, 2] - 1] - E[ik, table[:, 1] - 1]
    if np.isnan(e).any():
        raise SystemExit(f'!!! ndb.QP has no correction for {np.isnan(e).sum()} of the transitions')
    return e


def bse_kernel(bse_dir, sizes, iq=1):
    """The stored matrix sqrt(f) (exchange - W) sqrt(f), without E_c - E_v (Yambo adds it when it
    solves, K_stored_in_a_big_matrix.F:71). On disk: the blocks (k, k') with k <= k', one after the
    other, k' slowest, each column by column (K_blocks.F, io_BS.F). The rest is the Hermitian copy."""
    others = glob.glob(os.path.join(bse_dir, f'ndb.BS_Q{iq}_CPU_[1-9]*'))
    if others:
        raise SystemExit('!!! matrix written by several MPI tasks: not supported, use a serial BSE')
    x = _cplx(_get(_find(bse_dir, f'ndb.BS_Q{iq}_CPU_0'), 'BSE_RESONANT'))
    start = np.concatenate([[0], np.cumsum(sizes)])
    expected = sum(int(sizes[i]) * int(sizes[j]) for j in range(len(sizes)) for i in range(j + 1))
    if len(x) != expected:
        raise SystemExit(f'!!! BSE_RESONANT has {len(x)} elements, {expected} expected from the blocks')
    K = np.zeros((start[-1], start[-1]), complex)
    p = 0
    for j in range(len(sizes)):
        for i in range(j + 1):
            n = int(sizes[i]) * int(sizes[j])
            K[start[i]:start[i + 1], start[j]:start[j + 1]] = x[p:p + n].reshape(sizes[j], sizes[i]).T
            p += n
    up = np.triu(K, 1)
    return up + up.conj().T + np.diag(K.diagonal().real)


def bse_solution(bse_dir, iq=1):
    """Exciton energies (n) and eigenvectors (columns)."""
    p = _find(bse_dir, f'ndb.BS_diago_Q{iq}')
    return _cplx(_get(p, 'BS_Energies')).real, _cplx(_get(p, 'BS_EIGENSTATES')).T


# ---------------------------------------------------------------- screened interaction

def bse_energies(bse_dir, iq=1):
    """Only the exciton energies (Ha), sorted: also for a run that did not save its eigenvectors."""
    return np.sort(_cplx(_get(_find(bse_dir, f'ndb.BS_diago_Q{iq}'), 'BS_Energies')).real.ravel())


def screened_coulomb(d, dirs, rim_w=True):
    """W(q, G, G') = [ (eps^-1 - 1)(G, G') + delta ] v(q, G, G'), static, Hartree.

    v = 4 pi/(|q+G| |q+G'|) with the Coulomb cutoff, replaced for the first G by Yambo's average over
    the small cell around q (RIM). With rim_w the first G of W itself take the average of W (RIM-W).
    Same operations as K_screened_interaction.F with scatter_Gamp.F.

    Returns a dict: q (nq, 3) in 2 pi/alat, G (ng, 3), qpg (nq, ng) = |q+G| with the cutoff,
    v, epsm1, W (each nq, ng, ng); epsm1 is the symmetrized eps^-1. In a crystal without inversion,
    the q points reached through time reversal need the transpose of W (K_screened_interaction.F).
    """
    head = _find(dirs, 'ndb.em1s')
    G = _get(head, 'X_RL_vecs').T
    q = _get(head, 'HEAD_QPT').T
    nq, ng = len(q), len(G)
    if np.abs(G - d['G'][:ng]).max() > 1e-5:
        raise SystemExit('!!! ndb.em1s and ns.db1 have different G vectors')

    cut = _find(dirs, 'ndb.cutoff')
    qpg_all = _cplx(_get(cut, 'CUT_BARE_QPG')).T
    qpg = qpg_all[:, :ng]
    if np.abs(qpg.imag).max() > 1e-6:
        raise SystemExit('!!! complex |q+G| (box cutoff): not supported')
    qpg = qpg.real
    v = 4 * np.pi / (qpg[:, :, None] * qpg[:, None, :])

    # one q has the weight 1/(volume N_q); RIM_qpg and RIM_W hold twice (average x weight)/(4 pi)
    nqbz = _expand(d, q)[0].sum()
    to_ha = 4 * np.pi * d['volume'] * nqbz / 2

    rim = _find(dirs, 'ndb.RIM')
    par = _get(rim, 'PARS')
    if abs(par[9]) > 1e-9:
        raise SystemExit('!!! RIM anisotropy correction: not supported')
    r = _get(rim, 'RIM_qpg').transpose(2, 0, 1)
    m = _first(r.shape[1], ng, par[1] > 0.5)
    r = _pad(r, ng)
    v = np.where(m, r * to_ha, v)

    epsm1 = np.empty((nq, ng, ng), complex)
    for iq in range(nq):
        f = [p for dd in dirs for p in [os.path.join(dd, f'ndb.em1s_fragment_{iq + 1}')] if os.path.exists(p)]
        x = _cplx(_get(f[0] if f else head, f'X_Q_{iq + 1}'))
        epsm1[iq] = x[0].T + np.eye(ng)
    W = epsm1 * v

    if rim_w:
        f = _find(dirs, 'ndb.RIM_W')
        par = _get(f, 'PARS')
        r = _cplx(_get(f, 'RIM_W'))[:, :, :, 0].real.transpose(2, 1, 0)     # the BSE uses Re only
        m = _first(r.shape[1], ng, par[1] > 0.5)
        r = _pad(r, ng) * to_ha + np.eye(ng) * v
        W = np.where(m, r + 1j * epsm1.imag * v, W)
    return dict(q=q, G=G, qpg=qpg, v=v, epsm1=epsm1, W=W, nqbz=int(nqbz), qpg_all=qpg_all.real)


def _first(n, ng, diagonal):
    """True for G, G' among the first n (only G = G' if diagonal)."""
    i = np.arange(ng)
    m = (i[:, None] < n) & (i[None, :] < n)
    return m & np.eye(ng, dtype=bool) if diagonal else m


def _pad(r, ng):
    n = min(r.shape[1], ng)
    out = np.zeros((r.shape[0], ng, ng))
    out[:, :n, :n] = r[:, :n, :n]
    return out


# ---------------------------------------------------------------- wavefunctions, pair functions

def wavefunctions(save, d, bands):
    """Coefficients c(band, G) of the listed bands (from 1) at each irreducible k, and the integer
    components of their G vectors along b_1, b_2, b_3. Files ns.wf_fragments_<k>_<band group>."""
    p = os.path.join(save, 'ns.db1')
    npw = np.rint(_get(p, 'WFC_NG')).astype(int).ravel()
    grid = np.rint(_get(p, 'WFC_GRID')).astype(int)                   # (nk, npw_max), G index from 1
    g = _integer(d, d['G'])
    per_group = int(_get(_find(save, 'ns.wf'), 'BAND_GROUPS')[0])
    out = []
    for ik in range(len(d['k'])):
        n = npw[ik]
        c = np.empty((len(bands), n), complex)
        for grp in sorted({(b - 1) // per_group + 1 for b in bands}):
            f = _find(save, f'ns.wf_fragments_{ik + 1}_{grp}')
            with Dataset(f) as ds:                                    # band, spinor, G, re/im
                x = ds.variables[f'WF_COMPONENTS_@_SP_POL1_K{ik + 1}_BAND_GRP_{grp}']
                for i, b in enumerate(bands):
                    if (b - 1) // per_group + 1 == grp:
                        c[i] = _cplx(np.ma.filled(x[(b - 1) % per_group, 0, :n]).astype(np.float64))
        out.append((c, g[grid[ik, :n] - 1]))
    return out


def _integer(d, G):
    """Components along b_1, b_2, b_3 of vectors in 2 pi/alat units (rows); must be integers."""
    x = G @ (d['a'] / d['alat']).T
    n = np.rint(x).astype(int)
    if np.abs(x - n).max() > 1e-3:
        raise SystemExit('!!! vectors that are not reciprocal lattice vectors')
    return n


def _rotations(d):
    """Symmetries acting on the components along b_1, b_2, b_3, as integer matrices."""
    B = d['a'] / d['alat']
    R = np.array([B @ s @ np.linalg.inv(B) for s in d['sym']])
    if np.abs(R - np.rint(R)).max() > 1e-3:
        raise SystemExit('!!! a symmetry does not map the reciprocal lattice onto itself')
    return np.rint(R).astype(int)


def _is_time_reversed(d, i_sym):
    """Yambo's list holds the spatial operations S and then -S: those are used with a complex
    conjugation (WF_symm_kpoint.F, i_s > nsym/(i_time_rev+1))."""
    return d['time_rev'] and i_sym >= len(d['sym']) // 2


class Orbitals:
    """Periodic parts u(r) of the chosen bands at every k of the full grid, k = S k_irreducible, with
    Yambo's phases: c(S k, S G) = c(k, G), conjugated for time reversal (WF_symm_kpoint.F)."""

    def __init__(self, d, wf, bands, g_needed):
        self.d, self.wf, self.bands, self.R = d, wf, list(bands), _rotations(d)
        g_wf = np.max([np.abs(g @ r.T).max(axis=0) for _, g in wf for r in self.R], axis=0)
        # products of two orbitals reach 2 g_wf: no aliasing onto the G that are read
        self.grid = tuple(next_fast_len(int(n)) for n in 2 * g_wf + np.asarray(g_needed) + 1)
        self.k = np.array([self.R[s] @ (d['a'] / d['alat'] @ d['k'][i])
                           for i, s in zip(d['k_ibz'], d['k_sym'])])  # along b_1, b_2, b_3
        self._u = {}

    def u(self, ik, band):
        """u(r) at k point ik of the full grid (from 0), sum_G |c|^2 = 1 = mean of |u(r)|^2."""
        if (ik, band) not in self._u:
            s = self.d['k_sym'][ik]
            c, g = self.wf[self.d['k_ibz'][ik]]
            c = c[self.bands.index(band)]
            box = np.zeros(self.grid, complex)
            box[tuple((g @ self.R[s].T % self.grid).T)] = c.conj() if _is_time_reversed(self.d, s) else c
            self._u[ik, band] = ifftn(box, norm='forward')
        return self._u[ik, band]

    def pair(self, i, ik, j, ip, g):
        """rho(g) = <i k| exp(i (k - p + g) r) |j p> for integer vectors g (rows)."""
        f = ifftn(self.u(ik, i).conj() * self.u(ip, j))
        return f[tuple((np.asarray(g) % self.grid).T)]


def exchange_matrix(d, orb, table, qpg0, ng):
    """2/(V N_k) sum_{G /= 0} rho_t(G) v(G) rho_t'(G)*, rho_t(G) = <c k|exp(iGr)|v k>, v = 4 pi/|G|^2
    with the cutoff (K_exchange_kernel.F). qpg0(G) = |G| of the first q."""
    g = _integer(d, d['G'][1:ng])
    rho = np.array([orb.pair(c, k - 1, v, k - 1, g) for k, v, c in table])
    return 2 / (d['volume'] * len(d['k_ibz'])) * (rho * 4 * np.pi / qpg0[1:ng] ** 2) @ rho.conj().T


def screened_matrix(d, orb, table, w, ng, Ws, progress=False):
    """1/(V N_k) sum_GG' <c k|exp(i(q+G)r)|c' p> W_GG'(q) <v k|exp(i(q+G')r)|v' p>*, q = k - p
    (K_correlation_kernel_std.F). q is an irreducible q rotated by S, and W_{SG,SG'}(Sq) = W_GG'(q);
    for the q reached through time reversal W is transposed (K_screened_interaction.F).
    Ws: list of W arrays (nq, G, G'), usually [w['W']]; returns one matrix for each.
    At q = 0 Yambo sets <i k|j k> at G = 0 to exactly delta_ij (scatter_Bamp.F)."""
    B, R = d['a'] / d['alat'], orb.R
    g = _integer(d, w['G'][:ng])
    _, q_ibz, q_sym = _expand(d, w['q'])
    qs = np.array([R[s] @ (B @ w['q'][i]) for i, s in zip(q_ibz, q_sym)])
    n = len(table)
    out = np.zeros((len(Ws), n, n), complex)
    rows = {}
    for t, (k, v, c) in enumerate(table):
        rows.setdefault(k - 1, []).append((t, v, c))
    for count, ik in enumerate(rows):
        if progress and count % max(1, len(rows) // 10) == 0:
            print(f'    k point {count + 1} of {len(rows)}', flush=True)
        for ip in rows:
            if rows[ip][-1][0] < rows[ik][0][0]:
                continue                                              # below the diagonal: Hermitian
            q = orb.k[ik] - orb.k[ip]
            diff = qs - q
            hit = np.flatnonzero(np.abs(diff - np.rint(diff)).max(axis=1) < 1e-4)
            if len(hit) != 1:
                raise SystemExit('!!! k - p is not on the q grid')
            iq, s = q_ibz[hit[0]], q_sym[hit[0]]
            gg = g @ R[s].T + np.rint(diff[hit[0]]).astype(int)       # S(q + G) - (k - p)
            W = [x[iq][:ng, :ng].T if _is_time_reversed(d, s) else x[iq][:ng, :ng] for x in Ws]
            rho = {}
            for kind in (1, 2):                                       # v v' and c c'
                for a in {r[kind] for r in rows[ik]}:
                    for b in {r[kind] for r in rows[ip]}:
                        x = orb.pair(a, ik, b, ip, gg)
                        if np.abs(w['q'][iq]).max() < 1e-6:
                            x[0] = float(a == b)
                        rho[a, b] = x
            for t, v, c in rows[ik]:
                for tp, vp, cp in rows[ip]:
                    for i, x in enumerate(W):
                        out[i, t, tp] = rho[c, cp] @ x @ rho[v, vp].conj()
    norm = d['volume'] * len(d['k_ibz'])
    return [(np.triu(x, 1) + np.triu(x, 1).conj().T + np.diag(x.diagonal().real)) / norm for x in out]


def bse_cutoffs(bse_dir, iq=1):
    """Number of G vectors in the exchange and in W of the BSE run (variables_BS.F, PARS1), after
    checking that the matrix is exchange - W, W not diagonal, exchange without G = 0."""
    p = _find(bse_dir, f'ndb.BS_Q{iq}_CPU_0')
    x = _get(p, 'PARS1')
    if x[4] != 1 or x[5] != 1 or x[17] != 0 or x[8] != 0 or x[10] != 0:
        raise SystemExit('!!! this BSE is not exchange minus a full (not diagonal) W')
    with Dataset(p) as ds:
        kind = b''.join(np.ma.filled(ds.variables['X_kind'][:]).ravel()).decode(errors='ignore')
    if not kind.strip('\0 ').lower().startswith('bar'):
        raise SystemExit(f'!!! Lkind = {kind.strip()}: only "bar" is supported')
    return int(x[11]), int(x[12])


# ---------------------------------------------------------------- static Nanoquanta kernel

def optical_head(d, table, dirs, q0):
    """rho_t(G = 0) = <c k| exp(i q0 r) |v k> to first order in the small optical q0 (Cartesian, bohr^-1),
    from the dipoles i<c|r|v> of ndb.dipoles, rotated to the k of each transition."""
    p = _find(dirs, 'ndb.dipoles')
    par = _get(p, 'PARS')                                             # bands (2), v up to, c from
    first, last_v, first_c = int(par[0]), int(par[2]), int(par[3])
    sym = d['sym'] * d['alat'][None, None, :] / d['alat'][None, :, None]   # back to Cartesian
    dip, out = {}, []
    for k, v, c in table:
        i, s = d['k_ibz'][k - 1], d['k_sym'][k - 1]
        if i not in dip:
            f = _find([os.path.dirname(p)], f'ndb.dipoles_fragment_{i + 1}')
            dip[i] = _cplx(_get(f, f'DIP_iR_k_{i + 1:04d}_spin_0001'))     # (v, c, xyz)
        if not (first <= v <= last_v and first_c <= c < first_c + dip[i].shape[1]):
            raise SystemExit(f'!!! ndb.dipoles has no element for bands {v}, {c}')
        x = dip[i][v - first, c - first_c]
        x = sym[s] @ (x.conj() if _is_time_reversed(d, s) else x)
        out.append(-(x @ q0).conj())
    return np.array(out)


def nanoquanta(Kw, rho, c, tol=1e-6):
    """Static f_xc(G, G') [Ha bohr^3] whose matrix elements between pairs give the screened term of the BSE:
        c sum_GG' rho_t(G) f_xc(G, G') rho_t'(G')* = -Kw(t, t'),   c = 2/(V N_k)
    with rho (transitions, G). The inverse of rho is taken by singular values, dropping those below
    tol x the largest (TDDFT_Chi_static_nq_kernel in TDDFT_Chi_dynamic.F). Exact if the rank is the
    number of transitions. Returns f_xc, rank, all singular values / the largest."""
    u, s, vh = np.linalg.svd(rho, full_matrices=False)
    r = int((s > tol * s[0]).sum())
    inv = (vh[:r].conj().T / s[:r]) @ u[:, :r].conj().T               # (G, transitions)
    return -inv @ Kw @ inv.conj().T / c, r, s / s[0]


def yambo_kernel(chi_dir):
    """The static f_xc of an ndb.Chi of yambo-fxc: G vectors, |q+G|, q0 and f_xc(G, G') (first q),
    in the same convention as nanoquanta()."""
    p = os.path.join(chi_dir, 'ndb.Chi')
    f = os.path.join(chi_dir, 'ndb.Chi_fragment_1')
    f = f if os.path.exists(f) else p
    with Dataset(p) as ds:
        mode = b''.join(np.ma.filled(ds.variables['CHI_CONVENTION'][:]).ravel()).decode(errors='ignore')
    if not mode.strip().startswith('NQS (resonant only)'):
        raise SystemExit(f'!!! {p} is not a BSEChiOut= "nqs-res" kernel: {mode.strip()}')
    with Dataset(f) as ds:
        double = ds.variables['FXC_Q_1'].dtype == np.float64
    return dict(G=_get(p, 'CHI_RL_vecs').T, qpg=_cplx(_get(p, 'CHI_QPG'))[:, 0].real,
                q0=_get(p, 'CHI_OPTICAL_Q0'), double=double, fxc=_cplx(_get(f, 'FXC_Q_1'))[0].T)
