#!/bin/bash
#SBATCH --nodes 1
#SBATCH --ntasks 1
#SBATCH --cpus-per-task 28
#SBATCH -t 10-0:00:00
#SBATCH -p high
#SBATCH --output="/accounts/projects/pkline/randres/randres/rr_rep_recode7sd5/logs/%j.out"
#SBATCH --job-name decons7sd5

matlab -nodesktop -nodisplay < code/decons.m > logs/decons.m
