#!/bin/bash
#SBATCH --nodes 1
#SBATCH --ntasks 1
#SBATCH --cpus-per-task 16
#SBATCH -t 10-0:00:00
#SBATCH -p low
#SBATCH --output="/accounts/projects/pkline/randres/randres/rr_rep_recode7sd5/logs/%j.out"
#SBATCH --job-name mc_decon
#SBATCH -a 1-250
matlab -nodesktop -nodisplay < code/monte_carlos.m > logs/mc${SLURM_ARRAY_JOB_ID}.mout
