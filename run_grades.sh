#!/bin/bash
#SBATCH --nodes 1
#SBATCH --ntasks 1
#SBATCH --cpus-per-task 1
#SBATCH -t 10-0:00:00
#SBATCH -p low
#SBATCH --output="/accounts/projects/pkline/randres/randres/rr_rep_recode7sd5/logs/%j.out"
#SBATCH --job-name grades
#SBATCH -a 0-100
#SBATCH -d afterany:454380
module load gurobi/9.0.1 

ipython code/generate_grades.py > logs/grades${SLURM_ARRAY_JOB_ID}.txt