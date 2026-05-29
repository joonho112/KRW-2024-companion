#!/bin/bash

# Generate figures related to grade results (Figure 6-10, 12-17, F7-F12)
ipython code/generate_figures.py

# Genereate dependence diagnostics (Figure F3, F4)
stata-mp -b  do code/dependence_diagnostics.do

# Decision frontier figures (Figure F5, F6)
stata-mp -b  do code/decision_frontiers.do

# Print final grade results (Tables F5, F6)
stata-mp -b  do code/print_results.do

# Reprot R2 calculations
stata-mp -b  do code/rsquared.do

echo "Run Part 6 through the job scheduler"
