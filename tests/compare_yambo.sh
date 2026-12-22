#!/usr/bin/env bash
# Checks calculation = 'import_yambo' in a folder (default tests/si/yambo)
# that holds references from calculation = 'import' of the QE run behind the
# Yambo one: density_qe.ref (first column of density.dat, same grid) and
# bands_qe.ref (band_energies.dat, sorted lines: the two codes list the
# k-points in different orders). The head of W at the first q has no QE
# counterpart; it is compared with (1 + X_Q_1) x RIM_qpg of the Yambo files.
#   tests/compare_yambo.sh [dir]
set -e
cd "${1:-tests/si/yambo}"
dn=$(paste density_qe.ref density.dat | awk '
   NF < 2 {bad=1}
   {d=$1-$2; if (d<0) d=-d; if (d>m) m=d; if ($1>n) n=$1}
   END {if (bad || NR==0) print "mismatch"; else printf "%.2e", m/n}')
de=$(paste bands_qe.ref <(LC_ALL=C sort band_energies.dat) | awk '
   NF % 2 || NF == 0 {bad=1}
   {n=NF/2; for (i=1; i<=n; i++) {d=$i-$(i+n); if (d<0) d=-d; if (d>m) m=d}}
   END {if (bad || NR==0) print "mismatch"; else printf "%.2e", m+0}')
w=$(awk '/head of W at the first q/ {print $8}' import.out)
echo "   against the QE import: max |dE| = $de eV, max |dn|/n = $dn; head of W = $w"
awk -v a="$de" -v b="$dn" -v w="$w" 'BEGIN {
   if (a=="mismatch" || b=="mismatch" || a+0>1e-4 || b+0>1e-5 || w<77.28 || w>77.29) {
      print "   TEST FAILED"; exit 1 }
   print "   TEST PASSED" }'
