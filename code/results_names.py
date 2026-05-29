import pandas as pd
import numpy as np
import sys, subprocess, re, os
sys.path.append('code/drrank')
import drrank_distribution as ddist
from drrank import fit_multiple, fig_ranks, fit
from scipy.special import comb

import matplotlib.pyplot as plt
import seaborn as sns


### 1) Load the names data
data = pd.read_csv('data/theta_names_estimates.csv')


### 2) Estimate the prior
thetas = data.vst.values # set of estimates
s = data.vst_se.values # set of standard errors

# Initialize the estimator
G = ddist.prior_estimate(thetas, s, transform=lambda x: np.power(np.sin(x),2))

# Estimate the prior distribution 
G.estimate_prior(supp_points=5000, spline_order=5, seed=123)

# Save output
support = G.supp_theta
dens = G.prior_g['g_theta']
pd.DataFrame({'x':support, 'y':dens}).to_csv('dump/names_decon.csv', index=False)

# Execute NPMLE version
data[['vst','vst_se','njobs']].to_csv('dump/npmle_info_names.csv', index=False)
ans = subprocess.call('R CMD BATCH --no-save code/npmle_names.R logs/npmle_names.Rout', shell=True)
assert ans == 0


### 3) Compute posteriors
G.compute_posteriors(alpha=.05, g_theta=None)
posts = G.posterior_df
posts['obs_idx'] = posts.index+1


### 4) Compute pis
pis = G.compute_pis(g_theta=None, ncores=-1, power=0)
pis.T[np.triu_indices(pis.shape[0],1)] = 1-pis[np.triu_indices(pis.shape[0],1)]
np.fill_diagonal(pis,0.5)


### 5) Compute grades
orig_ranking = fit_multiple(pis, list(np.arange(0, 1, 0.01)) + [1], ncores=-1)
ranking = orig_ranking.merge(posts, how='left', on='obs_idx')
ranking['est'] = thetas
ranking['se'] = s
ranking['theta_rank'] = (-ranking.est).rank().astype(int) -1
ranking['post_theta_rank'] = (-ranking.pmean).rank().astype(int) -1
ranking['post_theta_dec'] = pd.qcut(-ranking.pmean, q=10, labels=False).astype(int)
ranking['post_theta_quart'] = pd.qcut(-ranking.pmean, q=4, labels=False).astype(int)

# Help a few solutions that get stuck
tmp = fit(pis, lamb=.3099)
ranking['grades_lamb0.31'] = tmp['grades_lamb0.3099']
tmp = fit(pis, lamb=.2299)
ranking['grades_lamb0.23'] = tmp['grades_lamb0.2299']


# Linear shrinkage 
theta_mean = ranking.est.mean()
theta_var = ranking.est.var() - (ranking.se**2).mean()
sweights = ranking.se**2/(theta_var + ranking.se**2)
ranking['post_linear'] = sweights*theta_mean + (1-sweights)*ranking.est
ranking['post_linear_theta_rank'] = (-ranking.post_linear).rank().astype(int) -1

# Save 
ranking.to_csv('dump/ranking_names.csv', index=False)

### 6) Figure 2a
group = 'grades_lamb0.25'
pis_sorted = np.zeros(pis.shape)
sort_order = np.lexsort((-ranking[group].values,-ranking['grades_lamb1'].values))

# Sort the pis
for i in range(pis.shape[0]):
    for j in range(pis.shape[0]):
        pis_sorted[i,j] = pis[sort_order[i],sort_order[j]]

fig, ax = plt.subplots(dpi=200)
res = sns.heatmap(1-pis_sorted, cmap="Blues", cbar_kws=dict(use_gridspec=False,location="left"), vmin=0, vmax=1,)
labels = [str(int(item.get_text())+1) for item in ax.get_yticklabels()]
ax.set_xticklabels(labels)
ax.set_yticklabels(labels)
plt.savefig("figures/figure2a.pdf", bbox_inches='tight')


### 7) Figures 2b-2c
# Compute DR and bar tau
lambda_strings = [x for x in ranking.keys() if 'grades_lamb' in x]
res = {}
for col in lambda_strings + ['theta_rank','post_theta_rank',
            'post_theta_dec','post_theta_quart','post_linear_theta_rank']:
    ranks = ranking[col].values
    try:
        lamb = float(re.findall('grades_lamb(.*)', col)[0])
    except:
        lamb = -99

    normfactor = comb(pis.shape[0],2)*2

    # Compute unconditional FCR
    DR = 0
    for r1 in set(ranks):
        for r2 in set(ranks):
            if r1 > r2:
                DR += np.sum(pis[ranks == r1,:][:,ranks == r2])
            if r1 < r2:
                DR += np.sum(pis.T[ranks == r1,:][:,ranks == r2])
    res["dr_"+col] = DR / normfactor

    # Compute loss under lambda = 1
    tau = 0
    for r1 in set(ranks):
        for r2 in set(ranks):
            if r1 > r2:
                tau += np.sum(pis.T[ranks == r1,:][:,ranks == r2])
                tau -= np.sum(pis[ranks == r1,:][:,ranks == r2])
            if r1 < r2:
                tau += np.sum(pis[ranks == r1,:][:,ranks == r2])
                tau -= np.sum(pis.T[ranks == r1,:][:,ranks == r2])
    res["tau_"+col] = tau / normfactor

df_lambdas = pd.DataFrame(
        {'lambda':[float(re.findall('grades_lamb(.*)', x)[0]) for x in lambda_strings],
         'DR':[res["dr_"+col] for col in lambda_strings],
         'num_groups':[len(set(ranking[col])) for col in lambda_strings],
         'tau':[res["tau_"+col] for col in lambda_strings],
        })

for col in ['theta_rank','post_theta_rank','post_theta_dec','post_theta_quart','post_linear_theta_rank']:
    df_lambdas['dr_{}'.format(col)] = res['dr_{}'.format(col)]
    df_lambdas['tau_{}'.format(col)] = res['tau_{}'.format(col)]

# Figure 2b
fig, ax1 = plt.subplots()
for (loss,mark,col) in [('binary','o','blue'),]:
    tmp = df_lambdas.loc[df_lambdas['lambda'] <= 0.4]
    for x, y, k  in zip(tmp['lambda'], tmp['DR'], tmp.num_groups):
        ax1.text(x, y, str(k), alpha=.7, color=col)    

plt.grid(axis='y', alpha=0.35, linewidth=1)
ax1.set_xlabel(r'$\lambda$')
ax1.set_ylabel('DR')
ax1.spines['right'].set_visible(False)
ax1.spines['top'].set_visible(False)
ax1.set_xlim(0,0.4)
ax1.set_ylim(0,0.1)
ax1.axvline(x=0.25, ls='--', alpha=0.5)
plt.xticks(rotation=45, fontsize=7)
plt.tight_layout()
plt.savefig('figures/figure2b.pdf')


# Figure 2c
fig, ax1 = plt.subplots()
ax1.scatter(1-df_lambdas.DR, df_lambdas.tau,
                alpha=0.6, marker='o', label=r'Binary')
ax1.scatter(1-df_lambdas.loc[df_lambdas['lambda'] == 0.25].DR, df_lambdas.loc[df_lambdas['lambda'] == 0.25].tau,
                edgecolors='r', facecolors='none', s=150)

mnames = [r"$\hat \theta$ rank",r"$\bar \theta$ rank",r"$\bar \theta$ deciles",r"$\bar \theta$ quart",r"$\bar \theta_{lin}$ rank"]
for idx, col in enumerate(['theta_rank','post_theta_rank','post_theta_dec','post_theta_quart','post_linear_theta_rank']):
    (x, y) = (1-df_lambdas.loc[df_lambdas['lambda'] == 0.25, 'dr_' + col], df_lambdas.loc[df_lambdas['lambda'] == 0.25, 'tau_' + col])
    ax1.scatter(x, y, c='teal', marker='o', alpha=0.7, s=10)
    if idx == 0:
        offset = (10, 25)
    elif idx == 1:
        offset = (30, 15)
    else:
        offset = (5, -28)
    ax1.annotate(mnames[idx], (x,y), xytext=offset, textcoords='offset pixels', arrowprops=dict(arrowstyle="->"), horizontalalignment='right', verticalalignment='bottom', size=7.5)

(x,y) = 1-df_lambdas.loc[df_lambdas['lambda'] == 0.25].DR, df_lambdas.loc[df_lambdas['lambda'] == 0.25].tau
ax1.annotate(r"$\lambda=0.25$", (x,y), xytext=(.9, .21),  arrowprops=dict(arrowstyle="->"),  horizontalalignment='right', verticalalignment='center', size=7.5)
ax1.set_xlabel('1-DR')
ax1.set_ylabel(r'$\bar{\tau}$')
ax1.set_ylim(0,0.5)
ax1.spines['right'].set_visible(False)
ax1.spines['top'].set_visible(False)
plt.tight_layout()

plt.savefig('figures/figure2c.pdf')


### 8) Figure 3
orig_ranking['condorcet_rank'] = orig_ranking['grades_lamb1']
orig_ranking['firstname'] = data.firstname
fig_ranks(ranking = orig_ranking, posterior_features = G.posterior_df,
		gradecol='grades_lamb0.25', trans=True,
		ylabels = 'firstname', ylabel_fontsize=6, save_path='figures/figure3.pdf')



