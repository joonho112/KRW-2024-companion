"""
Generate Figure 3: Posterior means and grades of first names.

Uses pre-computed ranking results from dump/ranking_names.csv.
No deconvolution or optimization needed.

Run from the book root:
    python3 _companion/code/generate_names_figure_3.py
"""
import matplotlib
matplotlib.use('Agg')

import pandas as pd
import numpy as np
import sys
sys.path.append('code/drrank')
from drrank import fig_ranks

# Load pre-computed data
ranking = pd.read_csv('dump/ranking_names.csv')
data = pd.read_csv('data/theta_names_estimates.csv')

# Reconstruct structures for fig_ranks
orig_ranking = ranking[['obs_idx'] + [c for c in ranking.columns if 'grades_lamb' in c]].copy()
orig_ranking['condorcet_rank'] = ranking['grades_lamb1']
orig_ranking['firstname'] = data.firstname.values

# Build posterior features DataFrame
posterior_features = ranking[['pmean', 'pmean_trans', 'lci', 'uci', 'lci_trans', 'uci_trans']].copy()

# Generate Figure 3
fig_ranks(
    ranking=orig_ranking,
    posterior_features=posterior_features,
    gradecol='grades_lamb0.25',
    trans=True,
    ylabels='firstname',
    ylabel_fontsize=6,
    save_path='figures/figure3.pdf',
    show_plot=False
)

print("Figure 3 saved to figures/figure3.pdf")
