import pandas as pd
import numpy as np
import sys, subprocess, re
sys.path.append('code/drrank')
import drrank_distribution as ddist
from drrank import fit, fit_multiple, fig_ranks
from scipy.special import comb
from matplotlib.patches import Rectangle
import matplotlib.lines as mlines
import matplotlib.pyplot as plt
import seaborn as sns

simdir = '/accounts/projects/pkline/randres/randres/report_cards/chrisfron/v46/'

# Test gender figure with simulated pis
pis = pd.read_csv(simdir + 'Pi_groupfx0_gender.csv', header=None)
pis_baseline = pd.read_csv('dump/Pi_groupfx0_gender.csv', header=None)

from scipy.stats import pearsonr   
print(pearsonr(pis.values.ravel(),pis_baseline.values.ravel()))


ranking = fit(pis.values, lamb=0.25)

data = pd.read_csv('data/theta_estimates_gender.csv')
names = pd.read_csv('dump/formatted_firm_names.csv')
data = data.merge(names, how='left', on='firm_id')
if ind == 1:
    data['firm_code'] = data.apply(lambda x:
        "{} ({})".format(x.firm_code, int(x.sic_combined)), axis=1)
ranking['firm_name'] = data.firm_code    

posteriors = pd.read_csv(simdir + 'posteriors_groupfx0_gender.csv', header=None)
posteriors.columns = ['pmean','pmean_sq','lci','uci']

fig_ranks(ranking = ranking.drop(['lci','uci'], axis=1), posterior_features = posteriors,
        gradecol='grades_lamb0.25', trans=None,
        ylabels = 'firm_name', ylabel_fontsize=6,
        reverse_labels=True,
        save_path='figures/grades_groupfx0_gender_simpis.jpg')
