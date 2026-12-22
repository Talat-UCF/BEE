#!/bin/bash
# make check-poles, first part: tools/poles_to_bee.py on a synthetic Yambo
# dump (make_synthetic.py) whose BSE exchange lives on the 19 G of the pole
# form: the pole form must give the lowest bright BSE state (1s) to 0.01 meV.
# Needs python3 with numpy.
set -e
cd "$(dirname "$0")"
python3 -c 'import numpy' 2>/dev/null || { echo "   SKIPPED (python3 with numpy not found)"; exit 0; }
python3 make_synthetic.py . > /dev/null
python3 ../../tools/poles_to_bee.py wpart.bin fxc.npz import.out --out fxc_pole.bin > poles.out
d=$(awk '/1s difference/ {print $NF=="meV" ? $(NF-1) : $NF}' poles.out)
echo "   synthetic dump: 1s of the pole form - 1s of the BSE = $d meV"
awk -v d="$d" 'BEGIN {if (d == "" || (d < 0 ? -d : d) > 0.01) {print "   TEST FAILED"; exit 1}
                      print "   TEST PASSED"}'
