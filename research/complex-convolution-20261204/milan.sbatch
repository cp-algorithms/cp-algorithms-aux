#!/bin/bash
#SBATCH --job-name=lc-fft-reg-pair
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=1G
#SBATCH --time=00:08:00
#SBATCH --constraint=EPYC_7763
#SBATCH --no-requeue
#SBATCH --output=slurm-%j.log
set -euo pipefail
umask 077
cd "${SLURM_SUBMIT_DIR:?}"
sha256sum --quiet --check files.sha256
srun --ntasks=1 --cpus-per-task=1 --cpu-bind=cores /usr/bin/python3 -I milan.py
