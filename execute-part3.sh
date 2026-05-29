#!/bin/bash
# NPMLE estimates of deconvolutions
R CMD BATCH --no-save code/npmle.R logs/npmle.Rout

# Plot resulting distributions (Figure 4, 5)
stata-mp -b  do code/plot_densities.do

echo "Submit part 4 to the job scheduler"
