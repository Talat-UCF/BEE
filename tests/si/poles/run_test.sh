#!/bin/bash
# make check-poles: extended Casida with f_xc poles (A) against the static
# kernel f(E_1) at its lowest state E_1 (B). Usage: run_test.sh BEE.x [RUN]
# (RUN: launcher, e.g. "mpirun -np 2"). Needs python3 with numpy.
set -e
BEE=$1; RUN=${2:-}
cd "$(dirname "$0")"
python3 -c 'import numpy' 2>/dev/null || { echo "   SKIPPED (python3 with numpy not found)"; exit 0; }
python3 make_si_poles.py A
$RUN $BEE kernel.in > kernel.out
$RUN $BEE exciton.in > exciton.out
# E_1 in Hartree (BEE hartree_ev = 2*13.605698): Eq0 (eV, relative to the pair (k_ref = 1, 4, 5)) + E(k_ref)
E1=$(python3 -c "
import numpy as np
eb = np.loadtxt('../band_energies.dat')[0]
e = float(open('Eq0').readline().split()[1])
print('%.17g' % ((e + eb[4] - eb[3]) / 27.211396))")
python3 make_si_poles.py B "$E1"
sed -e "s/fxc_A.bin/fxc_B.bin/" -e "s/fxcG vbar poles/fxcG vbar/" -e "s#'\.\./#'../../#g" \
    kernel.in > B/kernel.in
sed -e "/pole_file/d" -e "s#'\.\./#'../../#g" exciton.in > B/exciton.in
(cd B && $RUN $BEE kernel.in > kernel.out && $RUN $BEE exciton.in > exciton.out)
# the same without the poles (f_bg only): the poles must move the lowest state
mkdir -p C
sed -e "/pole_file/d" -e "s#'\.\./#'../../#g" -e "s#'F_kq_#'../F_kq_#g" \
    -e "s#'pairs.dat'#'../pairs.dat'#" exciton.in > C/exciton.in
(cd C && $RUN $BEE exciton.in > exciton.out)
# A again with factored kernels (F = y^H M y) and the iterative solver
mkdir -p D
sed -e "s#'\.\./#'../../#g" -e "s#'fxc_A.bin'#'../fxc_A.bin', kernel_format = 'factored'#" \
    kernel.in > D/kernel.in
sed -e "s#'\.\./#'../../#g" -e "s#x_corr = 1.0#x_corr = 1.0, solver = 'iterative', n_states = 10#" \
    exciton.in > D/exciton.in
(cd D && $RUN $BEE kernel.in > kernel.out && $RUN $BEE exciton.in > exciton.out)
python3 - <<'EOF'
import numpy as np
a = np.loadtxt('Eq0')[:, 1]
b = np.loadtxt('B/Eq0')[:, 1]
c = np.loadtxt('C/Eq0')[:, 1]
d = abs(b - a[0]).min()
n = len(a) - len(b)
print(f'   lowest state: {a[0]:.6f} eV with poles, {c[0]:.6f} eV without; '
      f'{n} extra states; min |E(static f(E_1)) - E_1| = {d:.2e} eV')
if n != 2 or d > 1e-6 or abs(a[0] - c[0]) < 1e-3:
    print('   TEST FAILED'); raise SystemExit(1)
x = np.loadtxt('D/Eq0')[:, 1]
ea, ed = np.loadtxt('epsilon_0'), np.loadtxt('D/epsilon_0')
dx = abs(x - a[:len(x)]).max()
de = abs(ed - ea)[:, 1:].max() / abs(ea[:, 1:]).max()
print(f'   factored kernels, iterative solver: max |dE| = {dx:.2e} eV (10 states), '
      f'max |d eps| / max |eps| = {de:.1e}')
if len(x) != 10 or dx > 1e-6 or de > 1e-3:
    print('   TEST FAILED'); raise SystemExit(1)
print('   TEST PASSED')
EOF
