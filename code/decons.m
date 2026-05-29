%%%Basic setup;
clear all;
rng(1234);

% Add relevant directories to path
addpath("code/matlab_support")


% Load the data for race
data = csvread('data/theta_estimates_matlab_race.csv');

% Other options
sims_post=10000000;

% Collect Table 3 and F4 results
tab3_all = [];
tab4_all = [];

% Estimate model with and without industry FE, save results
for group_fx = 0:1;

	% Get estimates
	[results_xi results_psi results_theta tab3 tab4 grid_results] = estimate_lsqnonlin(data,group_fx,'race','spline'); 
	[E_theta E_theta2 lci uci E_bar lci_bar uci_bar Pi Pi_sq Pi_psi Pi_xi Pi_bar] = get_posteriors(data,results_xi(:,1),results_xi(:,2)/sum(results_xi(:,2)),results_psi(:,1),results_psi(:,2)/sum(results_psi(:,2)),results_xi(1,3),results_xi(1,4),group_fx,group_fx,'race',sims_post);	
	tab3_all = [tab3_all tab3];
	tab4_all = [tab4_all tab4];

	% Export
	csvwrite(['dump/g_xi_groupfx' num2str(group_fx) '_race.csv'],results_xi);
	csvwrite(['dump/g_theta_groupfx' num2str(group_fx) '_race.csv'],results_theta);
    csvwrite(['dump/posteriors_groupfx' num2str(group_fx) '_race.csv'],[E_theta E_theta2 lci uci]);
    csvwrite(['dump/Pi_groupfx' num2str(group_fx) '_race.csv'],Pi);
 	csvwrite(['dump/Pi_sq_groupfx' num2str(group_fx) '_race.csv'],Pi_sq);
	csvwrite(['dump/grid_results_groupfx' num2str(group_fx) '_race.csv'],grid_results);

	if group_fx==1;
		csvwrite(['dump/g_psi_race.csv'],results_psi);
		csvwrite(['dump/Pi_psi_race.csv'],Pi_psi);
		csvwrite(['dump/Pi_xi_race.csv'],Pi_xi);
		csvwrite(['dump/Pi_bar_race.csv'],Pi_bar);
		csvwrite(['dump/posteriors_industry_race.csv'],[E_bar lci_bar uci_bar]);
	end;
end;


% Save log-normal race estimates for use in MC evaulations
[results_xi results_psi results_theta tab3 tab4] = estimate_lsqnonlin(data,0,'race','lognormal'); 
[E_theta E_theta2 lci uci E_bar lci_bar uci_bar Pi Pi_sq Pi_psi Pi_xi Pi_bar] = get_posteriors(data,results_xi(:,1),results_xi(:,2)/sum(results_xi(:,2)),results_psi(:,1),results_psi(:,2)/sum(results_psi(:,2)),results_xi(1,3),results_xi(1,4),0,0,'race',sims_post);	
csvwrite(['dump/g_xi_groupfx_lognorm_race.csv'],results_xi);
csvwrite(['dump/g_theta_groupfx_lognorm_race.csv'],results_theta);
csvwrite(['dump/posteriors_groupfx_lognorm_race.csv'],[E_theta E_theta2 lci uci]);
csvwrite(['dump/Pi_groupfx_lognorm_race.csv'],Pi);
csvwrite(['dump/Pi_sq_groupfx_lognorm_race.csv'],Pi_sq);


% Load the data for gender
data = csvread('data/theta_estimates_matlab_gender.csv');

% Estimate model with and without industry FE, save results
for group_fx = 0:1;

	% Get estimates
	[results_xi results_psi results_theta tab3 tab4 grid_results] = estimate_lsqnonlin(data,group_fx,'gender','spline'); 
	[E_theta E_theta2 lci uci E_bar lci_bar uci_bar Pi Pi_sq Pi_psi Pi_xi Pi_bar] = get_posteriors(data,results_xi(:,1),results_xi(:,2)/sum(results_xi(:,2)),results_psi(:,1),results_psi(:,2)/sum(results_psi(:,2)),results_xi(1,3),results_xi(1,4),group_fx,group_fx,'gender',sims_post);	
	tab3_all = [tab3_all tab3];
	tab4_all = [tab4_all tab4];

	% Export
	csvwrite(['dump/g_xi_groupfx' num2str(group_fx) '_gender.csv'],results_xi);
	csvwrite(['dump/g_theta_groupfx' num2str(group_fx) '_gender.csv'],results_theta);
    csvwrite(['dump/posteriors_groupfx' num2str(group_fx) '_gender.csv'],[E_theta E_theta2 lci uci]);
    csvwrite(['dump/Pi_groupfx' num2str(group_fx) '_gender.csv'],Pi);
 	csvwrite(['dump/Pi_sq_groupfx' num2str(group_fx) '_gender.csv'],Pi_sq);
 	csvwrite(['dump/grid_results_groupfx' num2str(group_fx) '_gender.csv'],grid_results);

	if group_fx==1;
		csvwrite(['dump/g_psi_gender.csv'],results_psi);
		csvwrite(['dump/Pi_psi_gender.csv'],Pi_psi);
		csvwrite(['dump/Pi_xi_gender.csv'],Pi_xi);
		csvwrite(['dump/Pi_bar_gender.csv'],Pi_bar);
		csvwrite(['dump/posteriors_industry_gender.csv'],[E_bar lci_bar uci_bar]);
	end;
end;

% Write Table 3 results
csvwrite(['tables/table3.csv'],tab3_all);
csvwrite(['tables/tableF4.csv'],tab4_all);


% Original industry codings
group_fx = 1;
data = csvread('data/theta_estimates_matlab_race_orig_sic.csv');
[results_xi results_psi results_theta tab3 tab4 grid_results] = estimate_lsqnonlin_altsupp(data,group_fx,'race','spline'); 
[E_theta E_theta2 lci uci E_bar lci_bar uci_bar Pi Pi_sq Pi_psi Pi_xi Pi_bar] = get_posteriors(data,results_xi(:,1),results_xi(:,2)/sum(results_xi(:,2)),results_psi(:,1),results_psi(:,2)/sum(results_psi(:,2)),results_xi(1,3),results_xi(1,4),group_fx,group_fx,'race',sims_post);	
csvwrite(['dump/posteriors_groupfx' num2str(group_fx) '_race_orig_sic.csv'],[E_theta E_theta2 lci uci]);
csvwrite(['dump/Pi_groupfx' num2str(group_fx) '_race_orig_sic.csv'],Pi);

data = csvread('data/theta_estimates_matlab_gender_orig_sic.csv');
[results_xi results_psi results_theta tab3 tab4 grid_results] = estimate_lsqnonlin_altsupp(data,group_fx,'gender','spline'); 
[E_theta E_theta2 lci uci E_bar lci_bar uci_bar Pi Pi_sq Pi_psi Pi_xi Pi_bar] = get_posteriors(data,results_xi(:,1),results_xi(:,2)/sum(results_xi(:,2)),results_psi(:,1),results_psi(:,2)/sum(results_psi(:,2)),results_xi(1,3),results_xi(1,4),group_fx,group_fx,'gender',sims_post);	
csvwrite(['dump/posteriors_groupfx' num2str(group_fx) '_gender_orig_sic.csv'],[E_theta E_theta2 lci uci]);
csvwrite(['dump/Pi_groupfx' num2str(group_fx) '_gender_orig_sic.csv'],Pi);