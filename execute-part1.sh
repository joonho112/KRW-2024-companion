#!/bin/bash

# NB: Required R packages to run npmle scripts
# "REBayes" and "Rmosek", which requires Mosek to be installed

# Activate python venv if installed (with python 3.11.0)
source .venv/bin/activate

# Install python packages from requirements.txt (pip list --format=freeze > requirements.txt)
pip install -r requirements.txt
source .venv/bin/activate # Activate again to ensure symlinks work

# Load Gurobi
module load gurobi/9.0.1


#### Names analysis
# Prepare and summarize names data (Table 1)
stata-mp -b  do code/generate_estimates_names.do

# Execute deconvolutions (do not install drrank from pip to 
# use source code in repo) and grades for names (Figures 2 and 3)
ipython code/results_names.py

# Plot densities for name results (Figure 1)
stata-mp -b  do code/plot_densities_names.do

# Create appendix Figures (Figure F1, F2)
stata-mp -b  do code/analyze_names.do


#### Firms analysis
# Prepare and summarize firm data (Table 2)
stata-mp -b  do code/generate_estimates.do
stata-mp -b  do code/sumstats.do 

echo "Now run Part 2 on the job scheduler"
