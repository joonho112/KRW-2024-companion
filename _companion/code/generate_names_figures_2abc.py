"""
Generate Figures 2a, 2b, 2c: Name ranking exercises.

Re-runs deconvolution and posterior computation to reconstruct the pis matrix,
then uses pre-computed grades from dump/ranking_names.csv (skipping Gurobi).

Run from the book root:
    python3 _companion/code/generate_names_figures_2abc.py
"""
import matplotlib
matplotlib.use('Agg')

import pandas as pd
import numpy as np
import sys, re
sys.path.append('code/drrank')
import drrank_distribution as ddist
from scipy.special import comb
import matplotlib.pyplot as plt
import seaborn as sns

print("=== Step 1: Load data ===")
data = pd.read_csv('data/theta_names_estimates.csv')
thetas = data.vst.values
s = data.vst_se.values

print("=== Step 2: Re-run deconvolution ===")
G = ddist.prior_estimate(thetas, s, transform=lambda x: np.power(np.sin(x), 2))
G.estimate_prior(supp_points=5000, spline_order=5, seed=123)

print("=== Step 3: Compute posteriors ===")
G.compute_posteriors(alpha=.05, g_theta=None)

print("=== Step 4: Compute pis matrix ===")
pis = G.compute_pis(g_theta=None, ncores=-1, power=0)
pis.T[np.triu_indices(pis.shape[0], 1)] = 1 - pis[np.triu_indices(pis.shape[0], 1)]
np.fill_diagonal(pis, 0.5)

print("=== Step 5: Load pre-computed grades ===")
ranking = pd.read_csv('dump/ranking_names.csv')

# ========== Figure 2a: Heatmap ==========
print("=== Generating Figure 2a ===")
group = 'grades_lamb0.25'
pis_sorted = np.zeros(pis.shape)
sort_order = np.lexsort((-ranking[group].values, -ranking['grades_lamb1'].values))

for i in range(pis.shape[0]):
    for j in range(pis.shape[0]):
        pis_sorted[i, j] = pis[sort_order[i], sort_order[j]]

fig, ax = plt.subplots(dpi=200)
res = sns.heatmap(1 - pis_sorted, cmap="Blues",
                  cbar_kws=dict(use_gridspec=False, location="left"),
                  vmin=0, vmax=1)
labels = [str(int(item.get_text()) + 1) for item in ax.get_yticklabels()]
ax.set_xticklabels(labels)
ax.set_yticklabels(labels)
plt.savefig("figures/figure2a.pdf", bbox_inches='tight')
plt.clf()
plt.close('all')
print("Figure 2a saved.")

# ========== Compute DR and tau for all lambdas ==========
print("=== Computing DR and tau for all lambdas ===")
lambda_strings = [x for x in ranking.keys() if 'grades_lamb' in x]
res = {}
for col in lambda_strings + ['theta_rank', 'post_theta_rank',
                              'post_theta_dec', 'post_theta_quart', 'post_linear_theta_rank']:
    ranks = ranking[col].values
    try:
        lamb = float(re.findall(r'grades_lamb(.*)', col)[0])
    except:
        lamb = -99

    normfactor = comb(pis.shape[0], 2) * 2

    DR = 0
    for r1 in set(ranks):
        for r2 in set(ranks):
            if r1 > r2:
                DR += np.sum(pis[ranks == r1, :][:, ranks == r2])
            if r1 < r2:
                DR += np.sum(pis.T[ranks == r1, :][:, ranks == r2])
    res["dr_" + col] = DR / normfactor

    tau = 0
    for r1 in set(ranks):
        for r2 in set(ranks):
            if r1 > r2:
                tau += np.sum(pis.T[ranks == r1, :][:, ranks == r2])
                tau -= np.sum(pis[ranks == r1, :][:, ranks == r2])
            if r1 < r2:
                tau += np.sum(pis[ranks == r1, :][:, ranks == r2])
                tau -= np.sum(pis.T[ranks == r1, :][:, ranks == r2])
    res["tau_" + col] = tau / normfactor

df_lambdas = pd.DataFrame(
    {'lambda': [float(re.findall(r'grades_lamb(.*)', x)[0]) for x in lambda_strings],
     'DR': [res["dr_" + col] for col in lambda_strings],
     'num_groups': [len(set(ranking[col])) for col in lambda_strings],
     'tau': [res["tau_" + col] for col in lambda_strings],
     })

for col in ['theta_rank', 'post_theta_rank', 'post_theta_dec', 'post_theta_quart', 'post_linear_theta_rank']:
    df_lambdas['dr_{}'.format(col)] = res['dr_{}'.format(col)]
    df_lambdas['tau_{}'.format(col)] = res['tau_{}'.format(col)]

# ========== Figure 2b: DR vs lambda ==========
print("=== Generating Figure 2b ===")
fig, ax1 = plt.subplots()
for (loss, mark, col) in [('binary', 'o', 'blue'), ]:
    tmp = df_lambdas.loc[df_lambdas['lambda'] <= 0.4]
    for x, y, k in zip(tmp['lambda'], tmp['DR'], tmp.num_groups):
        ax1.text(x, y, str(k), alpha=.7, color=col)

plt.grid(axis='y', alpha=0.35, linewidth=1)
ax1.set_xlabel(r'$\lambda$')
ax1.set_ylabel('DR')
ax1.spines['right'].set_visible(False)
ax1.spines['top'].set_visible(False)
ax1.set_xlim(0, 0.4)
ax1.set_ylim(0, 0.1)
ax1.axvline(x=0.25, ls='--', alpha=0.5)
plt.xticks(rotation=45, fontsize=7)
plt.tight_layout()
plt.savefig('figures/figure2b.pdf')
plt.clf()
plt.close('all')
print("Figure 2b saved.")

# ========== Figure 2c: Frontier ==========
print("=== Generating Figure 2c ===")
fig, ax1 = plt.subplots()
ax1.scatter(1 - df_lambdas.DR, df_lambdas.tau, alpha=0.6, marker='o', label=r'Binary')
ax1.scatter(1 - df_lambdas.loc[df_lambdas['lambda'] == 0.25].DR,
            df_lambdas.loc[df_lambdas['lambda'] == 0.25].tau,
            edgecolors='r', facecolors='none', s=150)

mnames = [r"$\hat \theta$ rank", r"$\bar \theta$ rank", r"$\bar \theta$ deciles",
          r"$\bar \theta$ quart", r"$\bar \theta_{lin}$ rank"]
for idx, col in enumerate(
        ['theta_rank', 'post_theta_rank', 'post_theta_dec', 'post_theta_quart', 'post_linear_theta_rank']):
    x_sc = float((1 - df_lambdas.loc[df_lambdas['lambda'] == 0.25, 'dr_' + col]).values[0])
    y_sc = float(df_lambdas.loc[df_lambdas['lambda'] == 0.25, 'tau_' + col].values[0])
    ax1.scatter(x_sc, y_sc, c='teal', marker='o', alpha=0.7, s=10)
    if idx == 0:
        offset = (10, 25)
    elif idx == 1:
        offset = (30, 15)
    else:
        offset = (5, -28)
    ax1.annotate(mnames[idx], (x_sc, y_sc), xytext=offset, textcoords='offset pixels',
                 arrowprops=dict(arrowstyle="->"), horizontalalignment='right',
                 verticalalignment='bottom', size=7.5)

x_val = (1 - df_lambdas.loc[df_lambdas['lambda'] == 0.25].DR).values[0]
y_val = df_lambdas.loc[df_lambdas['lambda'] == 0.25].tau.values[0]
ax1.annotate(r"$\lambda=0.25$", (x_val, y_val), xytext=(.9, .21),
             arrowprops=dict(arrowstyle="->"), horizontalalignment='right',
             verticalalignment='center', size=7.5)
ax1.set_xlabel('1-DR')
ax1.set_ylabel(r'$\bar{\tau}$')
ax1.set_ylim(0, 0.5)
ax1.spines['right'].set_visible(False)
ax1.spines['top'].set_visible(False)
plt.tight_layout()
plt.savefig('figures/figure2c.pdf')
plt.clf()
plt.close('all')
print("Figure 2c saved.")

print("\n=== All figures generated successfully ===")
