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


### Figures 5 and 12
for grp in ['race','gender']:
    loss = 'binary'
    theta_estimates = pd.read_csv('data/theta_estimates_{}.csv'.format(grp))

    for name in ['log_dif','industry_rfe']:
        ranking = pd.read_csv('dump/ranking_results_{}_{}_{}.csv'.format(name, loss, grp))

        # Relevant Pi_ij
        irfe = 0
        if name == "industry_rfe": irfe = 1
        pis = pd.read_csv('dump/Pi_groupfx{}_{}.csv'.format(irfe,grp), header=None).values
        pis.T[np.triu_indices(pis.shape[0],1)] = 1-pis[np.triu_indices(pis.shape[0],1)]
        np.fill_diagonal(pis,0.5)
        normfactor = comb(pis.shape[0],2)*2

        # Sort within group
        ranking['sort_order'] = ranking.groupby(['grades_lamb0.25','grades_lamb1'],
                                    sort=True).grouper.group_info[0]
        pis_sorted = np.zeros(pis.shape)
        sort_order = np.argsort(ranking.sort_order.values,0)

        # Sort the pis
        for i in range(pis.shape[0]):
            for j in range(pis.shape[0]):
                pis_sorted[i,j] = pis[sort_order[i],sort_order[j]]

        # pij plot
        lamb = 0.25
        fig, ax = plt.subplots(dpi=200)
        sns.heatmap(pis_sorted, cmap="Blues", vmin=0, vmax=1, ax=ax, cbar_kws=dict(use_gridspec=False, location="left"))
        for i in range(pis.shape[0]):
            for j in range(pis.shape[0]):
                if pis_sorted[i,j] >= 1/(1+lamb):
                    ax.add_patch(Rectangle((j,i), 1, 1, fill=False, edgecolor='red', lw=0.25, alpha=.7))

        ranks = ranking['grades_lamb0.25'].values
        ranks = ranks[sort_order]
        xlines = []
        for g in np.unique(ranks):
            stub = 0.5
            stub2 = 0.5
            start =  np.min(np.argwhere(ranks == g))-stub
            end = np.max(np.argwhere(ranks == g))+stub2
            xlines += [(start,end)]

        ax.hlines([s[1] for s in xlines], [s[0] for s in xlines], [s[1] for s in xlines], color='black')
        ax.hlines([s[1] for s in xlines], [s[1] for s in xlines],
                [ax.get_xlim()[1] for s in xlines], linestyle='dashed', color='black')
        ax.vlines([s[0] for s in xlines], [s[0] for s in xlines], [s[1] for s in xlines], color='black')
        ax.vlines([s[0] for s in xlines], [ax.get_ylim()[1]], [s[1] for s in xlines],
                linestyle='dashed', color='black')
        for idx, s in enumerate(xlines):
            ax.text(ax.get_xlim()[1]+.5, (s[0]+s[1])/2+1, r'$\bigstar$'*(idx+1))
        labels = [str(int(item.get_text())+1) for item in ax.get_xticklabels()]
        ax.set_xticklabels(labels)
        labels = [str(int(item.get_text())+1) for item in ax.get_yticklabels()]
        ax.set_yticklabels(labels)

        if grp == "race":
            if irfe == 0:
                plt.savefig(f"figures/figure5a.pdf", bbox_inches='tight')
            else:
                plt.savefig(f"figures/figure5b.pdf", bbox_inches='tight')
        elif grp == "gender":
            if irfe == 0:
                plt.savefig(f"figures/figure12a.pdf", bbox_inches='tight')
            else:
                plt.savefig(f"figures/figure12b.pdf", bbox_inches='tight')
        plt.close('all')


### Figures 7, 8, 14, and 15
for grp in ['race','gender']:
    for ind in [0,1]:
        loss = 'binary'
        name = ['log_dif','industry_rfe'][ind]
        data = pd.read_csv('data/theta_estimates_{}.csv'.format(grp))
        pis = pd.read_csv('dump/Pi_groupfx{}_{}.csv'.format(ind,grp), header=None).values
        ranking = pd.read_csv('dump/ranking_results_{}_{}_{}.csv'.format(name, loss, grp))
        ranking['condorcet_rank'] = ranking.grades_lamb1

        names = pd.read_csv('dump/formatted_firm_names.csv')
        data = data.merge(names, how='left', on='firm_id')
        if ind == 1:
            data['firm_code'] = data.apply(lambda x:
                "{} ({})".format(x.firm_code, x.sic_grouped_code), axis=1)
        ranking['firm_name'] = data.firm_code    

        # Add contractor status
        ranking['contractor'] = data.contractor.values

        posteriors = pd.read_csv('dump/posteriors_groupfx{}_{}.csv'.format(ind,grp), header=None)
        posteriors.columns = ['pmean','pmean_sq','lci','uci']

        if (grp == 'race') & (ind == 0):
            name = 'figure7'
        elif (grp == 'race') & (ind == 1):
            name = 'figure8'
        elif (grp == 'gender') & (ind == 0):
            name = 'figure14'
        elif (grp == 'gender') & (ind == 1):
            name = 'figure15'
        if grp == 'race':
            vline=False
        else:
            vline=True
        fig_ranks(ranking = ranking.drop(['lci','uci'], axis=1), posterior_features = posteriors,
                gradecol='grades_lamb0.25', trans=None,
                ylabels = 'firm_name', ylabel_fontsize=6,
                reverse_labels=True, addvline=vline,
                save_path='figures/{}.pdf'.format(name))

### Figure 9 and 16
for grp in ['race','gender']:
    # Load rankings
    ranking = pd.read_csv('dump/ranking_results_btwn_binary_{}.csv'.format(grp))
    ranking['firm_code'] = (-ranking.est).rank().astype(int).astype(str)
    ranking['condorcet_rank'] = ranking.grades_lamb1

    # Add grouping code
    tmp = pd.read_csv('data/theta_estimates_{}.csv'.format(grp))[['sic_combined','sic_grouped_code']].drop_duplicates()
    ranking = ranking.merge(tmp, how='left', on='sic_combined')
    
    # Posteriors
    data = pd.read_csv('data/theta_estimates_{}.csv'.format(grp))
    sics = np.sort(data.sic_combined.unique())
    inds = [np.argmax(data.sic_combined == c) for c in sics]
    posteriors = pd.read_csv('dump/posteriors_industry_{}.csv'.format(grp), header=None)
    posteriors = posteriors.iloc[inds,:]
    posteriors.columns = ['pmean','lci','uci']
    posteriors = posteriors.reset_index(drop=True)

    # industry effects normalized to be mean one, so need to shift by mean firm component (see Table 3)
    if grp == 'race':
        mean_v = 0.320
    else:
        mean_v = 1
    posteriors = posteriors*mean_v

    # Add firm names
    names = pd.read_csv('dump/formatted_sic_names.csv')
    ranking = ranking.merge(names, how='left', on='sic_combined')
    ranking['firm_name'] = ranking.sic_name + ranking.sic_grouped_code.apply(lambda x: " ({}) ".format(x))

    if (grp == 'race'):
        name = 'figure9'
        vline=False
    elif (grp == 'gender'):
        name = 'figure16'
        vline=True

    fig_ranks(ranking = ranking.drop(['lci','uci'], axis=1), posterior_features = posteriors,
            gradecol='grades_lamb0.25', trans=None,
            ylabels = 'firm_name', ylabel_fontsize=6,
            reverse_labels=True, addvline=vline,
            save_path='figures/{}.pdf'.format(name))

    # Print posteriors by sic
    print(posteriors)
    ranking['pmean'] = posteriors['pmean']
    print(ranking.groupby('grades_lamb0.25').pmean.mean())
    print(ranking.groupby('grades_lamb0.25').pmean.count())


### Figures 10 and 17
for grp in ['race','gender']:
    for ind in [0,1]:
        name = ['log_dif','industry_rfe'][ind]
        data = pd.read_csv('data/theta_estimates_{}.csv'.format(grp))
        ranking = pd.read_csv('dump/ranking_results_{}_binary_{}.csv'.format(name,grp))

        # Relevant Pi_ij
        pis = pd.read_csv('dump/Pi_groupfx{}_{}.csv'.format(ind,grp), header=None).values
        pis.T[np.triu_indices(pis.shape[0],1)] = 1-pis[np.triu_indices(pis.shape[0],1)]
        np.fill_diagonal(pis,0.5)
        normfactor = comb(pis.shape[0],2)*2

        # Compute unconditinal FCR
        group = 'grades_lamb0.25'
        ranks = ranking[group].values
        labels = [r'$\bigstar$'*c for c in range(1,len(ranking[group].unique())+1)]
        results = pd.DataFrame(columns=labels, index=labels)
        for r1 in set(ranks):
            for r2 in set(ranks):
                if r1 > r2:
                     results.loc[labels[r1-1],labels[r2-1]] = np.sum(pis[ranks == r1,:][:,ranks == r2]) / (
                            np.sum(pis[ranks == r1,:][:,ranks == r2]) + np.sum(pis.T[ranks == r1,:][:,ranks == r2]))
        results = results.fillna(0)

        # Construct figure
        mask = np.zeros_like(results, dtype=np.dtype('bool'))
        mask[np.triu_indices_from(mask)] = True

        fig, ax = plt.subplots(dpi=200)
        res = sns.heatmap(results, mask=mask, annot=True, fmt='.3f', cmap="Blues", cbar=False)
        plt.yticks(rotation=0) 
        if (grp == 'race') & (ind == 0):
            name = 'figure10a' 
        elif (grp == 'race') & (ind == 1):
            name = 'figure10b' 
        elif (grp == 'gender') & (ind == 0):
            name = 'figure17a' 
        elif (grp == 'gender') & (ind == 1):
            name = 'figure17b' 
        plt.savefig("figures/{}.pdf".format(name,grp), bbox_inches='tight')
        plt.close('all')


### Populate ranking, tau bar, and DR info
all_dfs = {}
models = ['log_dif','industry_rfe']
loss = 'binary'
for grp in ['race','gender']:
    theta_estimates = pd.read_csv('data/theta_estimates_{}.csv'.format(grp))

    for model_idx, name in enumerate(models):
        print("{} {}".format(name,loss))
        ranking = pd.read_csv('dump/ranking_results_{}_{}_{}.csv'.format(name, loss, grp))
        lambda_strings = [x for x in ranking.keys() if 'grades_lamb' in x]
        ranking['theta_rank'] = (-ranking.est).rank().astype(int) -1
        ranking['post_theta_rank'] = (-ranking.post_mean_beta).rank().astype(int) -1
        ranking['post_theta_dec'] = pd.qcut(-ranking.post_mean_beta, q=10, labels=False).astype(int)
        ranking['post_theta_quart'] = pd.qcut(-ranking.post_mean_beta, q=4, labels=False).astype(int)

        # Linear shrinkage 
        theta_mean = ranking.est.mean()
        theta_var = ranking.est.var() - (ranking.se**2).mean()
        sweights = ranking.se**2/(theta_var + ranking.se**2)
        ranking['post_linear'] = sweights*theta_mean + (1-sweights)*ranking.est
        ranking['post_linear_theta_rank'] = (-ranking.post_linear).rank().astype(int) -1

        # Relevant Pi_ij
        irfe = 1*(name == "industry_rfe")
        pis = pd.read_csv('dump/Pi_groupfx{}_{}.csv'.format(irfe, grp), header=None).values
        pis.T[np.triu_indices(pis.shape[0],1)] = 1-pis[np.triu_indices(pis.shape[0],1)]
        np.fill_diagonal(pis,0.5)
        normfactor = comb(pis.shape[0],2)*2

        # Loop over lambdas
        results = {}
        for col in lambda_strings + ['theta_rank','post_theta_rank',
                        'post_theta_dec','post_theta_quart','post_linear_theta_rank']:
            ranks = ranking[col].values
            try:
                lamb = float(re.findall('groups_lambda(.*)', col)[0])
            except:
                lamb = -99

            # Compute unconditional FCR
            FCR = 0
            for r1 in set(ranks):
                for r2 in set(ranks):
                    if r1 > r2:
                        FCR += np.sum(pis[ranks == r1,:][:,ranks == r2])
                    if r1 < r2:
                        FCR += np.sum(pis.T[ranks == r1,:][:,ranks == r2])
            results[col] = FCR / normfactor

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
            results["loss_"+col] = tau / normfactor

        # Make the plot
        df_lambdas = pd.DataFrame(
            {'lambda':[float(re.findall('grades_lamb(.*)', x)[0]) for x in lambda_strings],
             'FCR':[results[col] for col in lambda_strings],
             'num_groups':[len(set(ranking[col])) for col in lambda_strings],
             'loss':[results["loss_"+col] for col in lambda_strings],
            })
        df_lambdas['K'] = 1 + df_lambdas.loss/df_lambdas.FCR

        df_lambdas['theta_rank'] = results['theta_rank']
        df_lambdas['loss_theta_rank'] = results['loss_theta_rank']
        df_lambdas['post_theta_rank'] = results['post_theta_rank']
        df_lambdas['loss_post_theta_rank'] = results['loss_post_theta_rank']
        df_lambdas['post_theta_dec'] = results['post_theta_dec']
        df_lambdas['loss_post_theta_dec'] = results['loss_post_theta_dec']
        df_lambdas['post_theta_quart'] = results['post_theta_quart']
        df_lambdas['loss_post_theta_quart'] = results['loss_post_theta_quart']
        df_lambdas['post_linear_theta_rank'] = results['post_linear_theta_rank']
        df_lambdas['loss_post_linear_theta_rank'] = results['loss_post_linear_theta_rank']

        # Save dataframe
        all_dfs[(grp,name,loss)] = df_lambdas.copy()

# Write some stats to text file
with open('tables/reporting_statistics.txt', 'w') as file:
    for grp in ['race','gender']:
        for mod in ['log_dif','industry_rfe']:
            tmp = all_dfs[(grp, mod, 'binary')]

            file.write('\n\nStats for {} {}:'.format(grp,mod))    
            file.write('\nLambda 0.25 DR {:4.3f} tau {:4.3f}:'.format(
                    tmp.loc[tmp['lambda'] == 0.25].FCR.values[0],
                    tmp.loc[tmp['lambda'] == 0.25].loss.values[0]))    
            file.write('\nLambda 1 DR {:4.3f} tau {:4.3f}'.format(
                    tmp.loc[tmp['lambda'] == 1].FCR.values[0],
                    tmp.loc[tmp['lambda'] == 1].loss.values[0]))    

### Figure 6 and 13
for grp in ['race','gender']:
    stat = "FCR"
    fig, ax1 = plt.subplots()
    leg1, leg2 = [], []
    maxl = []
    for (typ,loss,col,fsty,wtg) in [
            ('log_dif','binary','b','normal','demi'),
                ('industry_rfe','binary','r','normal','demi')]:
        tmp = all_dfs[(grp, typ, loss)]
        maxl += [tmp.loc[tmp.FCR <= 0.05, 'lambda'].max()]
        tmp = tmp.loc[tmp['lambda'] <= 0.4]
        for x, y, k  in zip(tmp['lambda'], tmp[stat], tmp.num_groups):
            ax1.text(x, y, str(k), alpha=.5, color=col,
                    fontstyle=fsty, ma='center', fontweight=wtg, size='small')    

    plt.grid(axis='y', alpha=0.35, linewidth=1)
    ax1.set_xlabel(r'$\lambda$')
    ax1.set_ylabel('DR')
    ax1.spines['right'].set_visible(False)
    ax1.spines['top'].set_visible(False)
    ax1.set_xlim(0,0.4)
    if (grp == "race"):
        ax1.set_ylim(0,0.14)
    else:
        ax1.set_ylim(0,0.1)
    ax1.axvline(x=0.25, ls='--', alpha=0.5)
    blue_star = mlines.Line2D([], [], color='blue', marker='$1$', linestyle='None',
                              markersize=8, label='Baseline', alpha=0.5)
    red_square = mlines.Line2D([], [], color='red', marker='$1$', linestyle='None',
                              markersize=8, label='Industry effects', alpha=0.5)
    plt.legend(handles=[blue_star, red_square], loc='upper left')
    plt.xticks(rotation=45, fontsize=7)
    plt.tight_layout()
    if (grp == "race"):
        plt.savefig('figures/figure6a.pdf')
    if (grp == "gender"):
        plt.savefig('figures/figure13a.pdf')

for grp in ['race','gender']:
    fig, ax1 = plt.subplots()
    for color, col2, mark, loss, name, lab in [
                ('b','mediumpurple','o','binary','log_dif',r'Baseline'),
                ('b','mediumpurple','x','binary','industry_rfe',r'Industry effects')]:
        tmp = all_dfs[(grp, name, loss)]
        align = 'right'
        if ('Industry' in lab):
            align = 'left'
        ax1.scatter(1-tmp.FCR, tmp.loss,
                        alpha=0.6, marker=mark, label=lab, c=color)
        ax1.scatter(1-tmp.loc[tmp['lambda'] == 0.25].FCR, tmp.loc[tmp['lambda'] == 0.25].loss,
                    edgecolors='r', facecolors='none', s=150)
        (x, y) = (1-tmp.loc[tmp['lambda'] == 0.25].post_theta_rank, tmp.loc[tmp['lambda'] == 0.25].loss_post_theta_rank)
        ax1.scatter(x, y, c=col2, marker=mark, alpha=0.7, s=10)
        if grp == 'race':
            if name == 'industry_rfe':
                ax1.annotate(r"$\bar \theta$ rank", (x,y), xytext=(x-.02, y + .03),  arrowprops=dict(arrowstyle="->"),  horizontalalignment=align, verticalalignment='center', size=7.5)
            else:
                ax1.annotate(r"$\bar \theta$ rank", (x,y), horizontalalignment=align, verticalalignment='bottom', size=7.5)
        elif grp == 'gender':
            if name == 'industry_rfe':
                ax1.annotate(r"$\bar \theta$ rank", (x,y), xytext=(x - .02, y + .03),  arrowprops=dict(arrowstyle="->"),  horizontalalignment=align, verticalalignment='center', size=7.5)
            else:
                ax1.annotate(r"$\bar \theta$ rank", (x,y), xytext=(x - .02, y - .01),  arrowprops=dict(arrowstyle="->"),  horizontalalignment=align, verticalalignment='center', size=7.5)
        (x, y) = (1-tmp.loc[tmp['lambda'] == 0.25].theta_rank, tmp.loc[tmp['lambda'] == 0.25].loss_theta_rank)
        ax1.scatter(x, y, c=col2, marker=mark, alpha=0.7, s=10)
        if grp == 'race':
            ax1.annotate(r"$\hat \theta$ rank", (x,y), horizontalalignment=align, verticalalignment='bottom', size=7.5)
        elif grp == 'gender':
            if name == 'industry_rfe':
                 ax1.annotate(r"$\hat \theta$ rank", (x,y), xytext=(x - .03, y - .03),  arrowprops=dict(arrowstyle="->"),  horizontalalignment=align, verticalalignment='center', size=7.5)
            else:
                 ax1.annotate(r"$\hat \theta$ rank", (x,y), xytext=(x + .04, y - .03),  arrowprops=dict(arrowstyle="->"),  horizontalalignment=align, verticalalignment='center', size=7.5)

        (x,y) = 1-tmp.loc[tmp['lambda'] == 0.25].FCR, tmp.loc[tmp['lambda'] == 0.25].loss
        if ((color == 'b') & (name == "log_dif")):
            ax1.annotate(r"$\lambda=0.25$", (x,y), xytext=(.93, .19),  arrowprops=dict(arrowstyle="->"),  horizontalalignment=align, verticalalignment='center', size=7.5)
        elif color == 'b':
            ax1.annotate("", (x,y), xytext=(.93, .19),  arrowprops=dict(arrowstyle="->"),  horizontalalignment=align, verticalalignment='center', size=7.5)
        elif name == 'log_dif':
            ax1.annotate("", (x,y), xytext=(.91, .7),  arrowprops=dict(arrowstyle="->"),  horizontalalignment=align, verticalalignment='center', size=7.5)
        else:
            ax1.annotate(r"$\lambda=0.25$", (x,y), xytext=(.91, .7),  arrowprops=dict(arrowstyle="->"),  horizontalalignment=align, verticalalignment='center', size=7.5)

        (x, y) = (1-tmp.loc[tmp['lambda'] == 0.25].post_linear_theta_rank, tmp.loc[tmp['lambda'] == 0.25].post_linear_theta_rank)
        ax1.scatter(x, y, c=col2, marker=mark, alpha=0.7, s=10)
        talign = align
        if ('Industry' in lab):
            talign = 'left'
        ax1.annotate(r"$\bar \theta_{lin}$ rank", (x,y), horizontalalignment=talign, verticalalignment='bottom', size=7.5)

        (x, y) = (1-tmp.loc[tmp['lambda'] == 0.25].post_theta_dec, tmp.loc[tmp['lambda'] == 0.25].post_theta_dec)
        ax1.scatter(x, y, c=col2, marker=mark, alpha=0.7, s=10)
        ax1.annotate(r"$\bar \theta$ deciles", (x,y), horizontalalignment=align, verticalalignment='bottom', size=7.5)

        (x, y) = (1-tmp.loc[tmp['lambda'] == 0.25].post_theta_quart, tmp.loc[tmp['lambda'] == 0.25].post_theta_quart)
        ax1.scatter(x, y, c=col2, marker=mark, alpha=0.7, s=10)
        ax1.annotate(r"$\bar \theta$ quart", (x,y), horizontalalignment=align, verticalalignment='bottom', size=7.5)

    ax1.set_xlabel('1-DR')
    ax1.set_ylabel(r'$\bar{\tau}$')
    plt.legend(loc='best', markerscale=1)
    ax1.spines['right'].set_visible(False)
    ax1.spines['top'].set_visible(False)
    plt.tight_layout()
    plt.xlim([.65,1])

    if (grp == "race"):
        plt.savefig('figures/figure6b.pdf')
    if (grp == "gender"):
        plt.savefig('figures/figure13b.pdf')


### Figures F7-F10
loss = 'binary'
for grp in ['race','gender']:
    for ind in [0,1]:
        name = ['log_dif','industry_rfe'][ind]

        # Ranking
        ranking = pd.read_csv('dump/ranking_results_{}_{}_{}.csv'.format(name, loss, grp))

        # Keep relevant columns
        ranking = ranking[[c for c in ranking.columns if 'grades_lamb' in c]]
        ranking = ranking.sort_values('grades_lamb1')
        ranking = ranking.T.drop_duplicates(keep='first').T
        ranking.index = np.arange(ranking.shape[0]) 
        ranking.columns = [float(re.findall('grades_lamb(.*)', group)[0]) for group in ranking.columns]

        # Drop after lambda = 0.4
        ranking = ranking[[c for c in ranking.columns if c <= 0.5]]
        df = all_dfs[(grp,name,loss)]
        tmp = []
        for c in ranking.columns:
            tdf = df.loc[df['lambda'] == c]
            tmp += ["{:3.2f} ({:3.2f})".format(c, 1/(1+c))]
        ranking.columns = tmp

        fig, ax = plt.subplots(figsize=(8,10))
        sns.heatmap(ranking, cmap="coolwarm_r", cbar=False, ax=ax,
                annot=True, fmt='d', annot_kws={'fontsize':'xx-small','alpha':0.7})
        labels = [str(int(item.get_text())+1) for item in ax.get_yticklabels()]
        ax.set_yticklabels(labels)
        ax.set_xticklabels(ax.get_xticklabels(), rotation=45, horizontalalignment='right')
        ax.set_xlabel(r'$\lambda$ (implied threshold)')
        if (grp == 'race') & (ind == 0):
            name = 'figureF7' 
        elif (grp == 'race') & (ind == 1):
            name = 'figureF8' 
        elif (grp == 'gender') & (ind == 0):
            name = 'figureF9' 
        elif (grp == 'gender') & (ind == 1):
            name = 'figureF10' 
        plt.savefig("figures/{}.pdf".format(name,grp), bbox_inches='tight')
        plt.close('all')

### Figures F11-12
for grp in ['race','gender']:
    loss = 'binary'
    name = 'industry_rfe'
    data = pd.read_csv('data/theta_estimates_{}.csv'.format(grp))
    ranking = pd.read_csv('dump/ranking_results_industry_rfe_binary_{}_orig_sic.csv'.format(grp))

    names = pd.read_csv('dump/formatted_firm_names.csv')
    data = data.merge(names, how='left', on='firm_id')
    if ind == 1:
        data['firm_code'] = data.apply(lambda x:
            "{} ({})".format(x.firm_code, x.sic_qje), axis=1)
    ranking['firm_name'] = data.firm_code    

    # Add contractor status
    ranking['contractor'] = data.contractor.values

    posteriors = pd.read_csv('dump/posteriors_groupfx1_{}_orig_sic.csv'.format(grp), header=None)
    posteriors.columns = ['pmean','pmean_sq','lci','uci']

    if (grp == 'race'):
        name = 'figureF11'
        vline=False
    elif (grp == 'gender'):
        name = 'figureF12'
        vline=True

    fig_ranks(ranking = ranking.drop(['lci','uci'], axis=1), posterior_features = posteriors,
            gradecol='grades_lamb0.25', trans=None,
            ylabels = 'firm_name', ylabel_fontsize=6,
            reverse_labels=True, addvline=vline,
            save_path='figures/{}.pdf'.format(name))


