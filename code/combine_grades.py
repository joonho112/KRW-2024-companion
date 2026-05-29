import pandas as pd
import numpy as np
import sys, subprocess, re, os
sys.path.append('code/drrank')
import drrank_distribution as ddist
from drrank import fit, fig_ranks
import scipy
import multiprocessing

## possible loss functions
losses = ["binary"]
model_dir = 'data/'
theta_file_name = 'theta_estimates'
model_names = ['log_dif','industry_rfe','btwn']

# Loop over gender and race
for char in ['race','gender']:

    # Theta estiamtes
    theta_estimates = pd.read_csv(model_dir + "{}_{}.csv".format(theta_file_name,char))

    # Compute grades
    for model_idx, name in enumerate(model_names):
        for loss_idx, loss in enumerate(losses):

            # Load grades
            allg = []   
            for it in range(0,101):
                try:
                    allg += [pd.read_csv('dump/rankresults/ranking_results_{}_{}_{}_{}.csv'.format(name, loss, char, it)).set_index(
                            'obs_idx')]
                except:
                    print("No results for {} {} {} {}".format(name, loss, char, it))

            final_df = pd.concat(allg, axis=1).rename(columns={'grades_lamb1.0':'grades_lamb1'})
            final_df.reset_index().to_csv('dump/ranking_results_{}_{}_{}.csv'.format(name, loss, char), index=False)


