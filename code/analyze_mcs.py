import pandas as pd
import os
import sys
import numpy as np
import gurobipy as gp
from gurobipy import GRB
from scipy.special import comb
import scipy.io as sio
import matplotlib.pyplot as plt
import scipy
import re
from scipy.sparse.csgraph import connected_components
import multiprocessing
import matplotlib
matplotlib.use('Agg')
import seaborn as sns

pd.set_option('display.max_columns', None)
pd.set_option('display.max_rows', None)
pd.set_option('display.width', None)

models = ['groupfx0_race','groupfx_lognorm_race','groupfx1_race']
model_names = ['Baseline','Log-normal','Industry effects']
allresults = {}
dr_decomp = {}
missing = {}
loss = 'binary'
for model in models:
    missing[model] = []
    # Run through the full results
    mc_results = pd.DataFrame()
    for it in range(1,251):
        # Check for bad rep
        xis = pd.read_csv('mcs/results_xi_{}{}.csv'.format(model,it), header=None).values
        tab3 = pd.read_csv('mcs/tab3_{}{}.csv'.format(model,it), header=None).values
        if xis.shape == (1,1):
            # Collate
            print("Solution aborted for rep {} {}, within share {:4.3f}".format(model, it, tab3[-2][0]))
            for typ in ['full','oracle']:
                res = pd.DataFrame({'typ':typ,'it':it,'col':'grades_lamb0.25','within':tab3[-2][0]},
                                    index=[0])
                mc_results = pd.concat([mc_results,res], ignore_index=True)
            continue

        # Load the estimated pis
        pis = pd.read_csv('mcs/pis_full_{}{}.csv'.format(model,it), header=None).values

        np.fill_diagonal(pis,0.5)
        pis_dev = np.max(np.abs(pis - (1-pis.T)))
        pis.T[np.triu_indices(pis.shape[0],1)] = 1-pis[np.triu_indices(pis.shape[0],1)]

        # Load the oracle pis
        gpis = pd.read_csv('mcs/pis_oracle_{}{}.csv'.format(model,it), header=None).values
        np.fill_diagonal(gpis,0.5)
        gpis_dev = np.max(np.abs(gpis - (1-gpis.T)))
        gpis.T[np.triu_indices(gpis.shape[0],1)] = 1-gpis[np.triu_indices(gpis.shape[0],1)]

        # Pis bias
        gpis_vec = np.array(gpis.T[np.triu_indices(gpis.shape[0],1)]).ravel()
        pis_vec = np.array(pis.T[np.triu_indices(pis.shape[0],1)]).ravel()
        pis_bias = np.mean(pis_vec - gpis_vec)

        # Compute results by model
        for typ in ['full','oracle']:
            try:
                ests = pd.read_csv('mcs/dgp_{}{}.csv'.format(model,it), header=None)
                try:
                    ests.columns = ['theta','theta_hat','nus','s']
                except:
                    ests.columns = ['theta','theta_hat','nus','xi','eta','s']            
                ests['firm_idx'] = np.arange(len(ests)) + 1

                svar = np.var(ests.theta_hat) - np.mean(ests.s**2)

                # Load grades
                final_df = pd.read_csv('mcs/ranking_results_{}__{}_{}.csv'.format(typ,model,it))

                # Pis bias
                gpis_vec = np.array(gpis.T[np.triu_indices(gpis.shape[0],1)]).ravel()
                pis_vec = np.array(pis.T[np.triu_indices(pis.shape[0],1)]).ravel()
                pis_bias = np.mean(pis_vec - gpis_vec)

                # Loop over lambdas
                for col in ['grades_lamb0.25']:
                    ranks = final_df[col].values
                    normfactor = comb(pis.shape[0],2)*2
                    ngrades = len(np.unique(ranks))

                    # Compute unconditional FCR
                    FCR = 0
                    g_FCR = 0
                    for r1 in set(ranks):
                        for r2 in set(ranks):
                            if r1 > r2:
                                FCR += np.sum(pis[ranks == r1,:][:,ranks == r2])
                                g_FCR += np.sum(gpis[ranks == r1,:][:,ranks == r2])
                            if r1 < r2:
                                FCR += np.sum(pis.T[ranks == r1,:][:,ranks == r2])
                                g_FCR += np.sum(gpis.T[ranks == r1,:][:,ranks == r2])
                    FCR = FCR / normfactor
                    g_FCR = g_FCR / normfactor

                    # Compute tau
                    tau = 0
                    g_tau = 0
                    for r1 in set(ranks):
                        for r2 in set(ranks):
                            if r1 > r2:
                                tau += np.sum(pis.T[ranks == r1,:][:,ranks == r2])
                                tau -= np.sum(pis[ranks == r1,:][:,ranks == r2])
                                g_tau += np.sum(gpis.T[ranks == r1,:][:,ranks == r2])
                                g_tau -= np.sum(gpis[ranks == r1,:][:,ranks == r2])
                            if r1 < r2:
                                tau += np.sum(pis[ranks == r1,:][:,ranks == r2])
                                tau -= np.sum(pis.T[ranks == r1,:][:,ranks == r2])
                                g_tau += np.sum(gpis[ranks == r1,:][:,ranks == r2])
                                g_tau -= np.sum(gpis.T[ranks == r1,:][:,ranks == r2])
                    tau = tau / normfactor
                    g_tau = g_tau / normfactor

                    # Collate
                    res = pd.DataFrame({'typ':typ,'it':it,'col':col,
                                        'within':tab3[-2][0],
                                        'ngrades':ngrades,
                                        'FCR':FCR,'g_FCR':g_FCR,
                                        'tau':tau,'g_tau':g_tau,
                                        'pis_bias':pis_bias,
                                        'signal_var':svar,
                                        'pis_dev':pis_dev,
                                        'gpis_dev':gpis_dev},
                                        index=[0])

                    # Combine and print
                    mc_results = pd.concat([mc_results,res], ignore_index=True)
            except Exception as e:
                res = pd.DataFrame({'typ':typ,'it':it,'col':'grades_lamb0.25','within':tab3[-2][0]},
                                    index=[0])
                mc_results = pd.concat([mc_results,res], ignore_index=True)
                missing[model] += [it]
                print("{}".format(e))

    # Combine
    allresults[model] = mc_results.copy()

table = pd.DataFrame()
for m, name in zip(models,model_names):
    mc_results_all = allresults[m].copy()
    mc_results = allresults[m].copy()
    
    mc_results['risk'] = (1-0.25)*mc_results.g_FCR - 0.25*mc_results.g_tau
    if name == 'Baseline':
        table.loc['Oracle risk', name] = np.NaN
    table.loc['\quad $\mathbb{E}[\mathbb{E}_G[\tau(d^*,\theta)]]$', name] = mc_results.loc[mc_results.typ == 'oracle'].g_tau.mean()
    table.loc['\quad $\mathbb{E}[\mathbb{E}_G[DP(d^*,\theta)]]$', name] = mc_results.loc[mc_results.typ == 'oracle'].g_FCR.mean()
    table.loc['\quad $\mathbb{E}[\mathbb{E}_G[\mathcal{R}(d^*,\theta;\lambda=0.25)]]$', name] = mc_results.loc[mc_results.typ == 'oracle'].risk.mean()

    if name == 'Baseline':
        table.loc['Empirical risk', name] = np.NaN
    table.loc['\quad $\mathbb{E}[\mathbb{E}_G[\tau(\hat{d}^*,\theta)]]$', name] = mc_results.loc[mc_results.typ == 'full'].g_tau.mean()
    table.loc['\quad $\mathbb{E}[\mathbb{E}_G[DP(\hat{d}^*,\theta)]]$', name] = mc_results.loc[mc_results.typ == 'full'].g_FCR.mean()
    table.loc['\quad $\mathbb{E}[\mathbb{E}_G[\mathcal{R}(\hat{d}^*,\theta;\lambda=0.25)]]$', name] = mc_results.loc[mc_results.typ == 'full'].risk.mean()

    if name == 'Baseline':
        table.loc['Regret', name] = np.NaN
    table.loc['\quad $\mathbb{E}[\mathbb{E}_G[\mathcal{R}(\hat d^*,\theta;\lambda=0.25) - \mathcal{R}(d^*,\theta;\lambda=0.25)]]$', name] = mc_results.loc[mc_results.typ == 'full'].risk.mean() - mc_results.loc[mc_results.typ == 'oracle'].risk.mean()

    if name == 'Baseline':
        table.loc['Estimated risk components', name] = np.NaN
    table.loc['\quad $\mathbb{E}[\mathbb{E}_{\hat{G}}[\tau(d^*,\theta)]]$', name] = mc_results.loc[mc_results.typ == 'oracle'].tau.mean()
    table.loc['\quad $\mathbb{E}[\mathbb{E}_{\hat{G}}[\tau(\hat{d}^*,\theta)]]$', name] = mc_results.loc[mc_results.typ == 'full'].tau.mean()
    table.loc['\quad $\mathbb{V}(\mathbb{E}_{\hat{G}}[\tau(\hat{d}^*,\theta)] - E_{G}[\tau(\hat{d}^*,\theta)])^{0.5}$', name] = (mc_results.loc[mc_results.typ == 'full'].g_tau - mc_results.loc[mc_results.typ == 'full'].tau).std()

    table.loc['\quad $\mathbb{E}[\mathbb{E}_{\hat{G}}[DP(d^*,\theta)]]$', name] = mc_results.loc[mc_results.typ == 'oracle'].FCR.mean()
    table.loc['\quad $\mathbb{E}[\mathbb{E}_{\hat{G}}[DP(\hat{d}^*,\theta)]]$', name] = mc_results.loc[mc_results.typ == 'full'].FCR.mean()
    table.loc['\quad $\mathbb{V}(\mathbb{E}_{\hat{G}}[DP(\hat{d}^*,\theta)] - E_{G}[DP(\hat{d}^*,\theta)])^{0.5}$', name] = (mc_results.loc[mc_results.typ == 'full'].g_FCR - mc_results.loc[mc_results.typ == 'full'].FCR).std()

    table.loc['\# simulations w/ both', name] = int(mc_results.loc[mc_results.typ == 'oracle'].it.nunique())
    table.loc['\# oracle simulations', name] = int(mc_results_all.loc[mc_results_all.typ == 'oracle'].it.nunique())
    table.loc['\# empirical simulations', name] = int(mc_results_all.loc[mc_results_all.typ == 'full'].it.nunique())

with pd.option_context("max_colwidth", 1000):
    table.to_latex('tables/tableE1.tex',float_format="%.3f",escape=False,na_rep="")

# Bias calcs
for m, name in zip(models,model_names):
    mc_results = allresults[m].copy()
    mc_results['dr_bias'] = mc_results.FCR - mc_results.g_FCR
    print("\n {}".format(name))
    print(mc_results.groupby('typ').dr_bias.describe())



