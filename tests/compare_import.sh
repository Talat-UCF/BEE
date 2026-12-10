#!/usr/bin/env bash
# Compare two calculation = 'import' runs of the same system, e.g. a QE
# run with symmetry (unfolded by BEE) against a run with nosym/noinv.
# Only quantities that do not depend on the phase of each state are
# compared (the two runs may differ by a phase per state, or by a
# unitary mixing inside a group of degenerate states):
#   band energies                     max |dE| (eV)
#   density n(r)                      max |dn| / max n
#   sum over v <= n_occ < c, x,y,z of |D_vc(k)|^2, per k   max relative diff
# The dipole sum only uses complete groups of degenerate states: a group
# that is cut by the top of the window (nbnd_file) or that crosses n_occ
# is left out (states closer than tol_deg_eV, default 1e-3 eV, are one
# group). Both runs must use the same grid (n1, n2, n3) and nbnd_file.
#
#   tests/compare_import.sh dir1 dir2 n_occ [tol_E_eV] [tol_rel] [tol_deg_eV]
# defaults: tol_E_eV = 1e-4, tol_rel = 1e-4, tol_deg_eV = 1e-3. Exit
# status 1 if a difference is above its tolerance.
set -e
if [ $# -lt 3 ]; then
   echo "usage: $0 dir1 dir2 n_occ [tol_E_eV] [tol_rel] [tol_deg_eV]"; exit 2
fi
d1=$1; d2=$2; nocc=$3; tole=${4:-1e-4}; tolr=${5:-1e-4}; told=${6:-1e-3}
# band_energies.dat: one line per k, all bands of the QE run
nb=$(awk 'NR==1 {print NF}' "$d1/band_energies.dat")
nk=$(awk 'END {print NR}' "$d1/band_energies.dat")
# dipole_matrix.dat: nbnd_file^2 * 3 lines per k
nl=$(awk 'END {print NR}' "$d1/dipole_matrix.dat")
nd=$(awk -v n="$nl" -v k="$nk" 'BEGIN {b=int(sqrt(n/(3*k))+0.5)
   if (3*k*b*b != n) print 0; else print b}')
if [ "$nd" -le "$nocc" ]; then
   echo "   $d1/dipole_matrix.dat: $nl lines do not fit $nk k-points" \
        "with more than n_occ = $nocc bands"
   echo "   TEST FAILED"; exit 1
fi

de=$(paste "$d1/band_energies.dat" "$d2/band_energies.dat" | awk -v nb="$nb" '
   NF != 2*nb {bad=1}
   {for (i=1; i<=nb; i++) {d=$i-$(i+nb); if (d<0) d=-d; if (d>m) m=d}}
   END {if (bad) print "mismatch"; else printf "%.2e", m+0}')

dn=$(paste "$d1/density.dat" "$d2/density.dat" | awk '
   {d=$1-$4; if (d<0) d=-d; if (d>m) m=d; a=($1<0)?-$1:$1; if (a>n) n=a}
   END {printf "%.2e", m/n}')

# per k: bands 1..v are used as v and c..hi as c, where groups of
# degenerate states cut by n_occ or by the top of the window are removed
# (from the energies of dir1)
win() {
   awk -v nb="$nb" -v nd="$nd" -v no="$nocc" -v t="$told" '
      function deg(i) {d=$(i+1)-$i; if (d<0) d=-d; return d<t}
      {v=no; c=no+1; hi=nd
       if (deg(no)) {while (v>=1 && deg(v)) v--; while (c<nb && deg(c)) c++
                     c++}
       if (nd<nb) while (hi>=c && deg(hi)) hi--
       print NR-1, v, c, hi}' "$d1/band_energies.dat"
}
# dipole file: k, then n, m, x/y/z, one "(re,im)" per line
inv() {
   awk -F'[(,)]' -v nd="$nd" 'FNR==NR {v[$1]=$2; c[$1]=$3; h[$1]=$4; next}
      {l=FNR-1; blk=nd*nd*3; k=int(l/blk); r=l%blk; n=int(r/(3*nd))+1
       m=int(r/3)%nd+1
       if (n<=v[k] && m>=c[k] && m<=h[k]) s[k]+=$2*$2+$3*$3}
      END {for (k in v) printf "%d %.15e %d %d %d\n", k, s[k], v[k], c[k], h[k]}' \
      FS=' ' "$2" FS='[(,)]' "$1" | sort -n
}
tmp=$(mktemp -d)
win > "$tmp/w"
inv "$d1/dipole_matrix.dat" "$tmp/w" > "$tmp/1"
inv "$d2/dipole_matrix.dat" "$tmp/w" > "$tmp/2"
nx=$(awk -v no="$nocc" -v nd="$nd" '$2<no || $3>no+1 || $4<nd {n++}
   END {print n+0}' "$tmp/w")
dd=$(paste "$tmp/1" "$tmp/2" | awk '
   $1 != $6 {bad=1}
   {d=$2-$7; if (d<0) d=-d; if ($2>0 && d/$2>m) m=d/$2}
   END {if (bad || NR==0) print "mismatch"; else printf "%.2e", m+0}')
rm -rf "$tmp"

echo "   $nk k-points, $nb bands, dipoles for $nd bands; degenerate groups" \
     "cut by the window left out at $nx k-points"
echo "   max |dE| = $de eV, max |dn|/n = $dn, max rel. diff sum|D_vc|^2 = $dd"
awk -v a="$de" -v b="$dn" -v c="$dd" -v te="$tole" -v tr="$tolr" 'BEGIN {
   if (a=="mismatch" || c=="mismatch" || a+0>te+0 || b+0>tr+0 || c+0>tr+0) {
      print "   TEST FAILED"; exit 1 }
   print "   TEST PASSED" }'
