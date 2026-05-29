#!/bin/bash

# Monte Carlo evaluations
sbatch run_mcs_grades.sh  # Grades

echo "Wait until this is done"
echo "Now run Part 8 in Docker"