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

it = int(os.getenv('SLURM_ARRAY_TASK_ID'))
print("Working on lambda {}".format(it/100), flush=True)

# Loop over gender and race
for char in ['race','gender']:

    # Theta estiamtes
    theta_estimates = pd.read_csv(model_dir + "{}_{}.csv".format(theta_file_name,char))

    # Compute grades
    for model_idx, name in enumerate(model_names):
        for loss_idx, loss in enumerate(losses):

            if ((name == "btwn") & (loss == "weighted_sq")):
                continue
            
            # Load the pi_ij
            irfe = 0
            if name == "industry_rfe": irfe = 1
            if loss == "binary":
                if name == "btwn":
                    p_ij = pd.read_csv('dump/Pi_bar_{}.csv'.format(char), header=None).values

                    # Subset to unique industry values
                    sics = np.sort(theta_estimates.sic_combined.unique())
                    inds = [np.argmax(theta_estimates.sic_combined == c) for c in sics]
                    p_ij = p_ij[inds,:]
                    p_ij = p_ij[:,inds]
                else:
                    p_ij = pd.read_csv('dump/Pi_groupfx{}_{}.csv'.format(irfe,char), header=None).values
                p_ij.T[np.triu_indices(p_ij.shape[0],1)] = 1 - p_ij[np.triu_indices(p_ij.shape[0],1)]
            elif loss == "weighted_sq":
                p_ij = pd.read_csv('dump/Pi_sq_groupfx{}_{}.csv'.format(irfe,char), header=None).values
                mu_ij = p_ij.copy()
                np.fill_diagonal(mu_ij, 0.00000000000001)
                mu_ij = scipy.sparse.find(mu_ij)
            else:
                raise ValueError("Loss type not implemented")

            p_ij[p_ij == 0] = 0.0000001  
            np.fill_diagonal(p_ij, 0.5)

            ncores = multiprocessing.cpu_count()
            print("Computing grades with {} cores".format(ncores), flush=True)
            final_df = fit(p_ij, it/100, add_cond=False)

            # Add other info for first iteration only
            if it == 0:
                # merge firms' estimates and posteriors
                if name == "btwn":
                    theta_estimates_orig = theta_estimates.copy()
                    theta_estimates = theta_estimates.groupby('sic_combined').mean().reset_index().sort_values('sic_combined')

                final_df['est'] = theta_estimates['log_dif']
                final_df['se'] = theta_estimates['log_dif' + '_se']
                final_df['sic_combined'] = theta_estimates['sic_combined']
               
                pmeans = pd.read_csv('dump/posteriors_groupfx{}_{}.csv'.format(irfe,char), header=None)
                if name == "btwn":
                    pmeans['sic_combined'] = theta_estimates_orig.sic_combined
                    pmeans = pmeans.groupby('sic_combined').mean().reset_index().sort_values('sic_combined')
                final_df['post_mean_beta'] = pmeans[0].values
                final_df['pmean_sq'] = pmeans[1].values
                final_df['lci'] = pmeans[2].values
                final_df['uci'] = pmeans[3].values

            # Save
            final_df.to_csv('dump/rankresults/ranking_results_{}_{}_{}_{}.csv'.format(name, loss, char, it), index=False)


# Lambda .25 for original codings
name = 'industry_rfe'
if it == 25:
    for char in ['race','gender']:
        theta_estimates = pd.read_csv(model_dir + "{}_{}.csv".format(theta_file_name,char))
    
        p_ij = pd.read_csv('dump/Pi_groupfx1_{}_orig_sic.csv'.format(char), header=None).values
        p_ij.T[np.triu_indices(p_ij.shape[0],1)] = 1 - p_ij[np.triu_indices(p_ij.shape[0],1)]
        p_ij[p_ij == 0] = 0.0000001  
        np.fill_diagonal(p_ij, 0.5)

        ncores = multiprocessing.cpu_count()
        final_df = fit(p_ij, it/100, add_cond=True)        

        final_df['est'] = theta_estimates['log_dif']
        final_df['se'] = theta_estimates['log_dif' + '_se']
        final_df['sic_combined'] = theta_estimates['sic_qje']        

        pmeans = pd.read_csv('dump/posteriors_groupfx1_{}_orig_sic.csv'.format(char), header=None)
        final_df['post_mean_beta'] = pmeans[0].values
        final_df['pmean_sq'] = pmeans[1].values
        final_df['lci'] = pmeans[2].values
        final_df['uci'] = pmeans[3].values

        # Save
        final_df.to_csv('dump/ranking_results_industry_rfe_binary_{}_orig_sic.csv'.format(char), index=False)
