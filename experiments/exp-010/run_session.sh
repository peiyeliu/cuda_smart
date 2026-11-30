#!/bin/bash
# exp-010 timing sessions (one jobrunner job each): run_session.sh X1a|X1b|X2|X3|X4|X5 <reference json from X0>
# settings: experiments/exp-010/step0_config.json (fixed in Step 0). X3 / X5: the CPU baseline per workload (faster of L and P in X1) is picked when the job
# starts, by pick_baseline.py from the X1 output directories in X1_DIRS ("<X1a dir> <X1b dir>"), unless BASE_<w> is set.
set -e
PY=${PY:-python}
bases() { for w in "$@"; do v=BASE_$w; [ -n "${!v}" ] || { b=$($PY experiments/exp-010/pick_baseline.py $w $X1_DIRS); declare -g BASE_$w=$b; }; echo "$w baseline ${!v}"; done; }
X=$1; REF=$2; D=experiments/exp-010; C=data/exp010/corpus
$PY $D/quiet_start.py
S="$PY $D/harness_session.py --session $X --config $D/step0_config.json --out $JOB_OUT"
case $X in
X1a) $S --workloads w1a,w1b,w1b_default,nc --arms L,P,F,CE_d2,CE_c2,G --files "$C/chembl_*.smi" --ref "$REF" --once w1a:L ;;    # C2
X1a-ee) $S --workloads w1b --arms L,P-ee,CE_c2,G --files "$C/chembl_*.smi" --ref "$REF" ;;    # C4: post-hoc early-exit pool, W1b all rules, 1+3
X1b) $S --workloads w2 --arms L,P,F,CE_d2,CE_c2,G,T --files "$C/chembl_*.smi" --ref "$REF" --once w2:P ;;    # C3a
X2)  $S --workloads pol1,warm --arms G,Gw,Pw --skip pol1:Gw,pol1:Pw,warm:G --files "$C/chembl_*.smi" --ref "$REF" --pw-limit ;;    # C3b; REF = policy-gate references
X3)  bases w1a w2 nc; rc=0
     for N in 100 1000 10000 100000 1000000; do R=5; [ $N = 1000000 ] && R=3
       for w in w1a w2 nc; do b=BASE_$w
         $S --workloads $w --arms ${!b},CE_d2,CE_c2,G --file $C/perm0_1m.smi --first $N --reps $R --max-reps $R --calls 2 --tag _${w}_N$N || rc=1
       done
     done; exit $rc ;;
X4)  $S --workloads m85,m306,m502,m1155,m2458,m4860 --arms P,CE_d2,CE_c2,G --file $C/perm0_1m.smi --first 1000000 ;;
X5)  bases w1a w1b w2 nc; rc=0
     for w in w1a w1b w2 nc; do b=BASE_$w
       $S --workloads $w --arms ${!b},F,CE_d2,CE_c2,G --files "$C/zinc_*.smi" --reps 1 --warmup 0 --no-extra-reps --tag _$w || rc=1
     done; exit $rc ;;
*) echo "unknown session $X"; exit 2 ;;
esac
