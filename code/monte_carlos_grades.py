import numpy as np
import pandas as pd
import os,sys
sys.path.append('code/drrank')
from drrank import fit

# Simulation #
it = os.getenv('SLURM_ARRAY_TASK_ID')
if it is None:
    it = os.getenv('PBS_ARRAYID')

print("Working on iteration {}".format(it), flush=True)

# Loop over models
for mod in ['_groupfx0_race',
         '_groupfx_lognorm_race',
         '_groupfx1_race']:
    print(mod, flush=True)

    # Load the empirical pis
    if not os.path.exists('mcs/ranking_results_full_{}_{}.csv'.format(mod, it)):
        try:
            p_ij = pd.read_csv('mcs/pis_full{}{}.csv'.format(mod, it), header=None).values
            if p_ij.shape == (1,1):
                continue
            p_ij[p_ij == 0] = 0.0000001  
            np.fill_diagonal(p_ij, 0.5)

            grades = fit(p_ij, lamb=0.25)
            grades.to_csv('mcs/ranking_results_full_{}_{}.csv'.format(mod, it), index=False)
        except:
            pass

    # Load the oracle pis
    if not os.path.exists('mcs/ranking_results_oracle_{}_{}.csv'.format(mod, it)):
        try:
            p_ij = pd.read_csv('mcs/pis_oracle{}{}.csv'.format(mod, it), header=None).values
            p_ij[p_ij == 0] = 0.0000001  
            np.fill_diagonal(p_ij, 0.5)

            grades = fit(p_ij, lamb=0.25)
            grades.to_csv('mcs/ranking_results_oracle_{}_{}.csv'.format(mod, it), index=False)
        except:
            pass
