#!/bin/bash
#SBATCH --job-name=lc-fft-stream
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=8G
#SBATCH --time=00:40:00
#SBATCH --constraint=EPYC_7763
#SBATCH --output=stream-%j.log
set -u
cd "$SLURM_SUBMIT_DIR"
K=/cluster/scratch/okulkov
L=/dev/shm/okulkov-stream-$SLURM_JOB_ID; mkdir -m 700 $L; trap 'rm -rf $L' EXIT
cp -rL $K/lc-fft-reg-pair-20261204-e9f7123bb4a3/lib $L/lib; cp base stream $L/
R="$L/lib/ld-linux-x86-64.so.2 --inhibit-cache --library-path $L/lib"
for c in max_random_00 max_random_01 max_ans_zero_00; do
  cp $K/lc-fft-kernel-20261205-7207a911c3f0/extra/large/$c.in $L/in
  for i in $(seq 12); do
    for v in base stream; do
      [ $((i % 2)) = 0 ] && v=$([ $v = base ] && echo stream || echo base)
      /usr/bin/time -f "$c $i $v wall %e user %U sys %S" $R $L/$v < $L/in > $L/out 2>> $L/t || echo FAIL
      echo "$c $i $v $(sha256sum < $L/out | cut -c1-16)"
    done
  done
  rm $L/in
done
cat $L/t
