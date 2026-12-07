#!/bin/bash
#SBATCH --job-name=lc-fft-pb
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=2G
#SBATCH --time=00:10:00
#SBATCH --constraint=EPYC_7763
#SBATCH --output=pb-%j.log
cd "$SLURM_SUBMIT_DIR"
for r in 1 2 3; do for c in "512 64" "512 8" "8192 512" "8192 32" "65536 2048"; do for v in r4 r4f r8 r8f; do ./pb-gcc152 $v $c 8000; done; done; done
