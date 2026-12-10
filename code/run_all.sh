#!/usr/bin/env bash
# Re-run every exact check of the paper from the repository root:  bash code/run_all.sh
# Needs Python 3 with numpy (the first checker); steps012.py also needs scipy.
# Outputs go to code/**/<name>.out; the *.orig.out files are the outputs of the original runs
# (10 December 2026), kept for comparison.
set -u
cd "$(dirname "$0")/.."
A=code/lamb; R1=code/independent/review-0330; R2=code/independent/review-0420
export PYTHONPATH="$A:$R1"
python3 $A/cert210_check.py                         > $A/cert210_check.out  2>&1
python3 $A/cert_gen_check.py $A/cert210b.json        > $A/cert210b_check.out 2>&1
python3 $A/cert_gen_check.py $A/cert5.json           > $A/cert5_check.out    2>&1
python3 $A/cert_gen_check.py $A/cert5b.json          > $A/cert5b_check.out   2>&1
python3 $R1/audit.py $A/cert210.json 1 controls      > $R1/audit.out         2>&1
python3 $R1/blocks_eq.py                             > $R1/blocks_eq.out     2>&1
python3 $R2/audit5.py $A/cert5.json                  > $R2/audit5.out        2>&1
python3 $R2/audit5.py $A/cert5b.json                 > $R2/audit5b.out       2>&1
python3 $R2/audit5.py $A/cert210b.json               > $R2/audit210b.out     2>&1
python3 $R2/steps012.py                              > $R2/steps012.out      2>&1
for f in angles neigh affine; do python3 code/own/$f.py > code/own/$f.out 2>&1; done
echo done
