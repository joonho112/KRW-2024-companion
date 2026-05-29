#!/bin/bash

# Monte Carlo evaluations
sbatch run_mcs_decons.sh

echo "Wait until this is done"
echo "Now run Part 7 in Docker"