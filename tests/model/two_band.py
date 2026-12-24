#!/usr/bin/env python3
"""Two-band model on a square lattice in a strong pulse: BEE (length gauge,
dipoles, overlaps and velocities with random phases of the states) against the
exact solution in the frame k(t) = k + A(t), with dephasing and decay.

    two_band.py write DIR [N]    write the BEE input files (N x N k mesh)
    two_band.py compare DIR [N]  compare DIR/tddft_time.dat with the exact
                                 current and conduction occupation
"""
import os
import sys
import numpy as np

HB, BOHR, HB2M = 0.6582119569, 0.52917, 7.619964
A0, T, M, B, S = 4.0, 1.5, 1.2, 1.2, 0.3          # lattice (A), energies (eV)
T2, T1, TMAX, NT, EVERY = 2.0, 5.0, 12.0, 3000, 20
POL = np.array([0.8, 0.6])
SIG = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]],
                [[1, 0], [0, 1]]])


def ham(k):
    x, y = A0*k[:, 0], A0*k[:, 1]
    d = [T*np.sin(x), T*np.sin(y), M + B*(2 - np.cos(x) - np.cos(y)), S*np.cos(x)]
    return np.einsum('ik,iab->kab', np.array(d), SIG)


def grad(k):
    x, y = A0*k[:, 0], A0*k[:, 1]
    o = 0*x
    d = [[T*np.cos(x), o, B*np.sin(x), -S*np.sin(x)], [o, T*np.cos(y), B*np.sin(y), o]]
    return A0*np.einsum('jik,iab->kjab', np.array(d), SIG)


def mesh(n):
    return np.array([(i/n, j/n) for i in range(n) for j in range(n)])


def write(n):
    x = mesh(n)
    k = 2*np.pi*x/A0
    e, u = np.linalg.eigh(ham(k))
    u = u*np.exp(2j*np.pi*np.random.default_rng(1).random((n*n, 1, 2)))
    v = np.einsum('kan,kiab,kbm->knmi', u.conj(), grad(k), u)
    d = np.zeros_like(v)
    gap = (e[:, 1] - e[:, 0])[:, None]
    d[:, 0, 1], d[:, 1, 0] = 1j*v[:, 0, 1]/gap, -1j*v[:, 1, 0]/gap
    np.savetxt('band_energies.dat', e)
    np.savetxt('weight.dat', np.c_[x, 0*x[:, 0], 0*x[:, 0] + 2.0/n**2])
    for name, a in (('dipole_matrix.dat', d/BOHR), ('velocity_matrix.dat', v*BOHR/HB2M)):
        full = np.zeros((n*n, 2, 2, 3), complex)
        full[..., :2] = a
        with open(name, 'w') as f:
            f.writelines('(%.15e,%.15e)\n' % (z.real, z.imag) for z in full.ravel())
    with open('overlaps.dat', 'wb') as f:
        f.write(b'BEEOVL01')
        np.array([n*n, 1, 2, 2], 'i4').tofile(f)
        np.diag([A0/BOHR, A0/BOHR, 20.0]).tofile(f)
        i = np.arange(n*n).reshape(n, n)
        for a in (0, 1):
            kb = np.roll(i, -1, axis=a).ravel()
            s = np.einsum('kan,kam->knm', u.conj(), u[kb])
            np.array([a + 1, n], 'i4').tofile(f)
            (kb + 1).astype('i4').tofile(f)
            f.write(s.transpose(0, 2, 1).tobytes())       # Fortran order
    with open('tddft.in', 'w') as f:
        f.write(f"""&control
  calculation = 'tddft'
/
&system
  nk = {n*n}, weight_file = 'weight.dat'
/
&tddft
  band_energy_file = 'band_energies.dat', dipole_file = 'dipole_matrix.dat'
  velocity_file = 'velocity_matrix.dat', overlap_file = 'overlaps.dat'
  nbnd_total = 2, band_min = 1, band_max = 2, n_occ = 1
  e_max = 0.3, omega0 = 1.5, envelope = 'gaussian', tau = 2.0, t_center = 6.0
  pol_e1 = {POL[0]}, {POL[1]}, 0.0
  t2 = {T2}, t1 = {T1}, t_max = {TMAX}, n_time = {NT}, output_every = {EVERY}
/
""")


def compare(n):
    a = np.loadtxt('tddft_field.dat')[:, 2]
    out = np.loadtxt('tddft_time.dat')
    k = 2*np.pi*mesh(n)/A0
    dt = TMAX/HB/NT
    u = np.linalg.eigh(ham(k))[1]
    rho = u[:, :, :1]@u[:, :, :1].conj().transpose(0, 2, 1)
    g2, g1 = np.exp(-dt*HB/T2), np.exp(-dt*HB/T1)
    dj = dn = jmax = nmax = 0.0
    for i in range(NT + 1):
        if i % EVERY == 0:
            q = k + a[i]*POL
            j = 2.0/n**2*np.einsum('kab,kiba->i', rho, grad(q)).real
            c = np.linalg.eigh(ham(q))[1][:, :, 1]
            nc = 2.0/n**2*np.einsum('ka,kab,kb->', c.conj(), rho, c).real
            row = out[i//EVERY]
            dj = max(dj, abs(row[3:5] - j).max())
            dn = max(dn, abs(row[1] - nc))
            jmax = max(jmax, abs(j).max())
            nmax = max(nmax, nc)
        if i == NT:
            break
        e, u = np.linalg.eigh(ham(k + 0.5*(a[i] + a[i+1])*POL))
        uh = u.conj().transpose(0, 2, 1)
        r = uh@rho@u
        ph = np.exp(-1j*(e[:, 1] - e[:, 0])*dt)*g2
        r[:, 1, 0] *= ph
        r[:, 0, 1] *= ph.conj()
        r[:, 0, 0] = 1 + (r[:, 0, 0] - 1)*g1
        r[:, 1, 1] *= g1
        rho = u@r@uh
    print('   max |dJ| / max |J| = %.3f, max |dn_c| / max n_c = %.3f' % (dj/jmax, dn/nmax))
    ok = dj/jmax < 0.04 and dn/nmax < 0.02
    print('   TEST PASSED' if ok else '   TEST FAILED')
    return 0 if ok else 1


if __name__ == '__main__':
    mode, folder = sys.argv[1:3]
    size = int(sys.argv[3]) if len(sys.argv) > 3 else 24
    os.makedirs(folder, exist_ok=True)
    os.chdir(folder)
    if mode == 'write':
        write(size)
    else:
        sys.exit(compare(size))
