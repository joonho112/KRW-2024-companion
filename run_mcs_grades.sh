#!/bin/bash
#SBATCH --nodes 1
#SBATCH --ntasks 1
#SBATCH --cpus-per-task 1
#SBATCH -t 10-0:00:00
#SBATCH -p high
#SBATCH --output="/accounts/projects/pkline/randres/randres/rr_rep_recode7sd5/logs/%j.out"
#SBATCH --job-name mc_grades
#SBATCH -a 1-250
cd /accounts/projects/pkline/randres/randres/rr_rep
source .venv/bin/activate
module load gurobi/9.0.1 

ipython code/monte_carlos_grades.py > logs/grades${SLURM_ARRAY_JOB_ID}.txt
