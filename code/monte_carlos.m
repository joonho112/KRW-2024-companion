%%%Basic setup;
clear all;
rng(15238);

% Add relevant directories to path
addpath("code/matlab_support")

nsims = 250;
it = str2num(getenv('SLURM_ARRAY_TASK_ID'))
if isempty(it);
	it = str2num(getenv('PBS_ARRAYID'))
end;

% Load the data for race
orig_data = csvread('data/theta_estimates_matlab_race.csv');
d=orig_data(:,1);
D=dummyvar(d);
s=orig_data(:,3);

% Simulate across models
models = {
		'_groupfx0_race',
		'_groupfx_lognorm_race',
		'_groupfx1_race',
		 } 

% Fix draws for replicability
rnv_draws = normrnd(0,1,size(orig_data,1),nsims,3);
nu_draws = zeros(size(orig_data,1),nsims,3);
for m = 1:length(models) 
	results_xi = csvread(['dump/g_xi', models{m}, '.csv']);	
	supp_xi = results_xi(:,1);
	g_xi = results_xi(:,2) / sum(results_xi(:,2));
	
	nu_draws(:,:,m) = reshape(randsample(supp_xi,size(orig_data,1)*nsims,true,g_xi),size(orig_data,1),nsims);
	
	if isequal(models{m},'_groupfx1_race') == 1
		results_psi = csvread(['dump/g_psi_race.csv']);	
		supp_psi = results_psi(:,1);
		g_psi = results_psi(:,2) / sum(results_psi(:,2));

		eta_draws = reshape(randsample(supp_psi,size(D,2)*nsims,true,g_psi),size(D,2),nsims);
	end
end

for m = 1:length(models) 
	models{m}

	% Original densities / supports
	results_xi = csvread(['dump/g_xi', models{m}, '.csv']);	
	supp_xi = results_xi(:,1);
	g_xi = results_xi(:,2) / sum(results_xi(:,2));
	mu = results_xi(1,3);
	beta = results_xi(1,4);
	supp_psi=1;
	g_psi=1;
	sims_post=10000000;

	% Draw rngs
	if isequal(models{m},'_groupfx1_race') == 1
		results_psi = csvread(['dump/g_psi_race.csv']);	
		supp_psi = results_psi(:,1);
		g_psi = results_psi(:,2) / sum(results_psi(:,2));

		nus = nu_draws(:,it,m).*(D*eta_draws(:,it));
	else
		nus = nu_draws(:,it,m);
	end

	% Compute thetas
	thetas = s.^beta .* nus;

	% Compute theta_hats
	theta_hat = thetas + rnv_draws(:,it,m).*s;
	data = [d theta_hat s];
	if isfile(['mcs/dgp' models{m} num2str(it) '.csv'])
		% Do nothing
	else
		csvwrite(['mcs/dgp' models{m} num2str(it) '.csv'], [thetas theta_hat nus s]);
	end;

	% Compute models if neccessary
	if isfile(['mcs/results_xi'  models{m} num2str(it) '.csv'])
		% Do nothing
	else
		if isequal(models{m},'_groupfx0_race') == 1
			[results_xi results_psi results_theta tab3 tab4] = estimate_lsqnonlin(data,0,'race','spline');    
		elseif isequal(models{m},'_groupfx1_race') == 1
			[results_xi results_psi results_theta tab3 tab4] = estimate_lsqnonlin(data,1,'race','spline');   
		elseif isequal(models{m},'_groupfx_lognorm_race') == 1
			[results_xi results_psi results_theta tab3 tab4] = estimate_lsqnonlin(data,0,'race','lognormal');    
		end;

		csvwrite(['mcs/tab3' models{m} num2str(it) '.csv'],tab3);
		csvwrite(['mcs/results_xi' models{m} num2str(it) '.csv'],results_xi);
		csvwrite(['mcs/results_psi' models{m} num2str(it) '.csv'],results_psi);
		csvwrite(['mcs/results_theta' models{m} num2str(it) '.csv'],results_theta);
	end;
	
	if isfile(['mcs/pis_full'  models{m} num2str(it) '.csv'])
		% Do nothing
	else
		results_xi = csvread(['mcs/results_xi' models{m} num2str(it) '.csv']);	
		results_psi = csvread(['mcs/results_psi' models{m} num2str(it) '.csv']);	
		if size(results_xi,1) > 1
			if isequal(models{m},'_groupfx0_race') == 1
			   	[E_theta E_theta2 lci uci E_bar lci_bar uci_bar Pi Pi_sq Pi_psi Pi_xi Pi_bar] = get_posteriors(data,results_xi(:,1),results_xi(:,2)/sum(results_xi(:,2)),results_psi(:,1),results_psi(:,2)/sum(results_psi(:,2)),results_xi(1,3),results_xi(1,4),0,0,'race',sims_post);
			elseif isequal(models{m},'_groupfx1_race') == 1
			   	[E_theta E_theta2 lci uci E_bar lci_bar uci_bar Pi Pi_sq Pi_psi Pi_xi Pi_bar] = get_posteriors(data,results_xi(:,1),results_xi(:,2)/sum(results_xi(:,2)),results_psi(:,1),results_psi(:,2)/sum(results_psi(:,2)),results_xi(1,3),results_xi(1,4),1,1,'race',sims_post);
			elseif isequal(models{m},'_groupfx_lognorm_race') == 1
			   	[E_theta E_theta2 lci uci E_bar lci_bar uci_bar Pi Pi_sq Pi_psi Pi_xi Pi_bar] = get_posteriors(data,results_xi(:,1),results_xi(:,2)/sum(results_xi(:,2)),results_psi(:,1),results_psi(:,2)/sum(results_psi(:,2)),results_xi(1,3),results_xi(1,4),0,0,'race',sims_post);
			end;
			csvwrite(['mcs/posteriors_full' models{m} num2str(it) '.csv'],[E_theta E_theta2 lci uci]);
			csvwrite(['mcs/pis_full' models{m} num2str(it) '.csv'],Pi);
		end;

		% Run one-level posteriors in cases where industry model wants 100% within share
		tab3 = csvread(['mcs/tab3' models{m} num2str(it) '.csv']);	
		if (tab3(16,1) >= .99) && isequal(models{m},'_groupfx1_race')
			display("estimating one level model")
			[results_xi results_psi results_theta tab3 tab4] = estimate_lsqnonlin(data,0,'race','spline');    
			csvwrite(['mcs/results_xi' models{m} num2str(it) '.csv'],results_xi);
			csvwrite(['mcs/results_psi' models{m} num2str(it) '.csv'],results_psi);
			csvwrite(['mcs/results_theta' models{m} num2str(it) '.csv'],results_theta);
			[E_theta E_theta2 lci uci E_bar lci_bar uci_bar Pi Pi_sq Pi_psi Pi_xi Pi_bar] = get_posteriors(data,results_xi(:,1),results_xi(:,2)/sum(results_xi(:,2)),results_psi(:,1),results_psi(:,2)/sum(results_psi(:,2)),results_xi(1,3),results_xi(1,4),0,0,'race',sims_post);
			csvwrite(['mcs/posteriors_full' models{m} num2str(it) '.csv'],[E_theta E_theta2 lci uci]);
			csvwrite(['mcs/pis_full' models{m} num2str(it) '.csv'],Pi);
		end;
	end;

	% Compute oracle rule posteriors
	if isfile(['mcs/pis_oracle' models{m} num2str(it) '.csv'])
		% Do nothing
	else
		if isequal(models{m},'_groupfx1_race') == 1
	   		[E_theta E_theta2 lci uci E_bar lci_bar uci_bar Pi Pi_sq Pi_psi Pi_xi Pi_bar]=get_posteriors(data,supp_xi,g_xi,supp_psi,g_psi,mu,beta,1,1,'race',sims_post);
	   	else
	   		[E_theta E_theta2 lci uci E_bar lci_bar uci_bar Pi Pi_sq Pi_psi Pi_xi Pi_bar]=get_posteriors(data,supp_xi,g_xi,supp_psi,g_psi,mu,beta,0,0,'race',sims_post);
		end;

		%Export results;
		csvwrite(['mcs/posteriors_oracle' models{m} num2str(it) '.csv'],[E_theta E_theta2 lci uci]);
		csvwrite(['mcs/pis_oracle' models{m} num2str(it) '.csv'],Pi);
	end;
end