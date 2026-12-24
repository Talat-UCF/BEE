# Independent-particle epsilon of bands 1-4 x 5-9 from band_energies.dat and
# dipole_matrix.dat of BEE, against the reference of exciting. exciting
# symmetrises the tensor (cubic): it is compared with (xx + yy + zz)/3.
BEGIN { ha = 27.211386; vol = 76.7610348; dl = 0.0055; nv = 4; nb = 9; nk = 8 }
FNR == 1 { file++ }
/^#/ { next }
file == 1 { n++; w[n] = $1/ha; im[n] = $2; re[n] = $3; next }
file == 2 { for (b = 1; b <= nb; b++) e[FNR, b] = $b/ha; next }
{ # lines (re,im): k outer, band n, band m, direction inner
  l = FNR - 1
  m = int(l/3) % nb + 1; b = int(l/(3*nb)) % nb + 1; k = int(l/(3*nb*nb)) + 1
  if (b <= nv && m > nv) {
    gsub(/[()]/, ""); split($0, z, ",")
    d[k, b, m] += (z[1]^2 + z[2]^2)/3
  }
  last = FNR
}
END {
  for (i = 1; i <= n; i++) {
    x = 0; y = 0
    for (k = 1; k <= nk; k++) for (b = 1; b <= nv; b++) for (m = nv + 1; m <= nb; m++) {
      p = e[k, m] - e[k, b] - w[i]; q = e[k, m] - e[k, b] + w[i]
      x += d[k, b, m]*(dl/(p^2 + dl^2) - dl/(q^2 + dl^2))
      y += d[k, b, m]*(p/(p^2 + dl^2) + q/(q^2 + dl^2))
    }
    c = 4*3.14159265358979*2/nk/vol
    x = c*x - im[i]; y = 1 + c*y - re[i]
    if (x < 0) x = -x; if (y < 0) y = -y
    if (x > dx) dx = x; if (y > dy) dy = y
    if (im[i] > big) big = im[i]
  }
  printf "   %d energies, max Im eps = %.2f, max |d Im| = %.1e, max |d Re| = %.1e\n", n, big, dx, dy
  if (n < 50 || last != 3*nk*nb*nb || big < 1 || dx > 5e-3 || dy > 5e-3) {
    print "   TEST FAILED"; exit 1 }
  print "   TEST PASSED"
}
