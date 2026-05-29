#!/bin/bash
#PBS -N mcs
#PBS -l nodes=1:ppn=20,mem=100gb
#PBS -j oe
#PBS -o logs/log${PBS_JOBID}.txt
#PBS -t 150-250
cd /mnt/share/ekroselab/report_cards/replication
matlab -nodesktop -nodisplay < code/monte_carlos.m > logs/mc${PBS_JOBID}.mout
