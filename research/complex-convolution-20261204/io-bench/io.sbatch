#!/bin/bash
#SBATCH --job-name=lc-fft-io
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=8G
#SBATCH --tmp=4G
#SBATCH --time=00:20:00
#SBATCH --constraint=EPYC_7763
#SBATCH --output=io-%j.log
set -u
cd "$SLURM_SUBMIT_DIR"
K=/cluster/scratch/okulkov
uname -r; df -T /dev/shm "$TMPDIR" | tail -2
L=/dev/shm/okulkov-io-$SLURM_JOB_ID; mkdir -m 700 $L; trap 'rm -rf $L' EXIT
cp -rL $K/lc-fft-reg-pair-20261204-e9f7123bb4a3/lib $L/lib; cp lwb-gcc152 $L/bin
R="$L/lib/ld-linux-x86-64.so.2 --inhibit-cache --library-path $L/lib"
for r in 1 2 3 4 5; do
  $R $L/bin format 25600 > /dev/null
  for d in $L "$TMPDIR"; do
    for c in 25600 409600 3276800; do
      $R $L/bin both $c > $d/o.txt 2> $L/e; echo "$(basename $d) $(cat $L/e)"; rm $d/o.txt
    done
  done
done
