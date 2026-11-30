#!/bin/bash
# exp-011 timed sessions (one jobrunner job each, quiet machine): run_session.sh M0|X1a|X1b|X3 <gate job output dir>
# job: jobrunner job run --exp exp-011 --owner <name> --gpus 1 --cpus 22 --mem 24 -- bash experiments/exp-011/run_session.sh <S> <dir>
# Settings: experiments/exp-011/step0_config.json. References: exp-010 X0 (job 7l3v) for the five workloads; the RDKit-pool references of
# gate G0 (<dir>/gate/ref_matrix_*.json) for the matching benchmark. Anchors: the faster of L and P in exp-010.
set -e
PY=${PY:-python}
X=$1; GATE=$2; D=experiments/exp-011; C=data/exp010/corpus
export NVCC=${NVCC:-nvcc}
$PY $D/quiet_start.py
S="$PY $D/harness_session.py --session $X --config $D/step0_config.json --out $JOB_OUT"
X0=research/results/exp-010/exp-010-20261126-174739-7l3v/gate/ref_chembl.json
rc=0
case $X in
M0) REF=$GATE/gate/ref_matrix_chembl.json; REF100=$GATE/gate/ref_matrix_s100k.json; test -f $REF; test -f $REF100
    # full ChEMBL: bridge arm B (exp-007 c2_pipeline), the four Matcher arms, PAINS-only G_new / CE_new; 1 warm-up + 3
    $S --workloads u1155,pains --arms B,G_old,G_new,CE_old,CE_new --skip pains:B,pains:G_old,pains:CE_old --files "$C/chembl_*.smi" --ref $REF --tag _full || rc=1
    # R3 anchor on full ChEMBL: one timed run, after the other arms have read the corpus
    $S --workloads u1155 --arms P --reps 1 --warmup 0 --no-extra-reps --files "$C/chembl_*.smi" --ref $REF --tag _r3 || rc=1
    # seed-0 100k (first 100k of perm0_1m); R3 here 1 + 3
    $S --workloads u1155 --arms P,G_old,G_new,CE_old,CE_new --file $C/perm0_1m.smi --first 100000 --ref $REF100 --tag _100k || rc=1 ;;
X1a) $S --workloads w1a,w1b,w1b_default,nc --arms P,L,P-ee,G_old,G_new,CE_old,CE_new \
       --skip w1a:L,w1a:P-ee,w1b:P,w1b_default:L,w1b_default:P-ee,nc:L,nc:P-ee --files "$C/chembl_*.smi" --ref $X0 || rc=1 ;;
X1b) $S --workloads w2 --arms L,G_old,G_new,CE_old,CE_new --files "$C/chembl_*.smi" --ref $X0 || rc=1 ;;
X3)  # break-even N sweep: first N molecules of the seed-0 permutation, fresh process and a second in-process call; anchor first (it is the reference)
     for N in 100 1000 10000 100000 1000000; do R=5; [ $N = 1000000 ] && R=3
       for w in w1a:P w2:L nc:P; do
         $S --workloads ${w%:*} --arms ${w#*:},G_new,CE_new --file $C/perm0_1m.smi --first $N --reps $R --max-reps $R --calls 2 --tag _${w%:*}_N$N || rc=1
       done
     done ;;
*) echo "unknown session $X"; exit 2 ;;
esac
exit $rc
