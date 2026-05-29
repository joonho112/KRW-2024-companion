#!/bin/bash
#PBS -N mcs
#PBS -l nodes=1:ppn=1,mem=10gb
#PBS -j oe
#PBS -o logs/log${PBS_JOBID}.txt
#PBS -t 150-250

cd /mnt/share/ekroselab/report_cards/replication
source /mnt/share/ekroselab/report_cards/report_cards_replication_old/.venv/bin/activate
module load gurobi/952

ipython code/monte_carlos_grades.py > logs/grades${PBS_JOBID}.txt
