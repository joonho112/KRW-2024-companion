function [results_xi results_psi results_theta tab3 tabf4 grid_results] = estimate_lsqnonlin(data,group_fx,characteristic,model);    
		
	% Check for iteration number
	it = str2num(getenv('SLURM_ARRAY_TASK_ID'))
	if isempty(it);
		it = str2num(getenv('PBS_ARRAYID'))
	end;

	% Parse the data
	d=data(:,1);
	theta_hat=data(:,2);
	s=data(:,3);
			
	%Number of points in support grids: 1000 for 1-level, 50 for 2-level;
	supp_pts=200;	
	if group_fx==0;
		supp_pts=1000;
	end;

	%Orders of splines (can be grid): T=5 for 1-level; T_xi=5, T_psi=3 for 2-level;
	T_xi_grid=5;
	T_psi_grid=5;

	%Penalization parameter (can be grid);
	% optimum for 1-level is c_xi=0.067;
	% optima for 2-level are c_xi=0.1050 and c_psi= 0.0025;
    if isequal(characteristic,'race')==1;
		c_xi_grid=0.08:0.005:0.12;
		c_psi_grid=0.0025:0.0025:0.02;
		if group_fx==0;
			c_xi_grid=0.001:0.001:0.2;
			c_psi_grid=0;
		end;
	end;
	% optimum for 1-level is c_xi=0.0037;
	% optima for 2-level are c_xi=0.0200 and c_psi=0.0025;
    if (isequal(characteristic,'gender')==1);
		c_xi_grid=0.01:0.0025:0.03;
		c_psi_grid=0.0025:0.0025:0.03;
		if group_fx==0;
			c_xi_grid=0.00025:0.00025:0.01;
			c_psi_grid=0;
		end;
	end;
	
	%General optimization options;
	options_fmin=struct('Display','off','MaxFunEvals',100000,'MaxIter',5000,'GradObj','off','TolFun',1e-6,'UseParallel',false);

	%Number of bootstrap trials;
	B=500;

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%% COMPUTE GMM ESTIMATES %%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

	%GMM estimates;
        n_params=3+group_fx;
        n_moments=length(moment_conditions(zeros(n_params,1),data,0,group_fx,characteristic));

		%First-step equally weighted;
        if isempty(it) == 0
        	"Doing `one-step' limited GMM"
			opts=struct('Display','off','MaxFunEvals',100000,'MaxIter',10,'GradObj','off','TolFun',1e-6,'UseParallel',false);
        	if group_fx == 0
		        startp = [-1.1789, -1.5761, 0.5099]'
		    else
		        startp = [-1.1598, -1.9752, 0.5193, -0.7595]'
		   	end
	        [delta_hat J_hat]=lsqnonlin(@(x)moment_conditions_w(x,data,0,group_fx,characteristic,eye(n_moments)),startp,[],[],opts);
	    else
	    	opts = options_fmin;
	        delta_hat=[];
	        J_hat=Inf;
	        for j=1:1000;
	            [delta_hat_temp J_hat_temp]=lsqnonlin(@(x)moment_conditions_w(x,data,0,group_fx,characteristic,eye(n_moments)),randn(n_params,1),[],[],opts);
	            if J_hat_temp<J_hat;
	                J_hat=J_hat_temp;
	                delta_hat=delta_hat_temp;
	            end;
	        end;
	     end

		%Get cov matrix of moment conditions;
		[g1 Omega1]=moment_conditions(delta_hat,data,1,group_fx,characteristic);
		W = chol(inv(Omega1));

		%Second-step optimally weighted;
        [delta_hat_2 J_hat_2] = lsqnonlin(@(x)moment_conditions_w(x,data,0,group_fx,characteristic,W),delta_hat,[],[],opts);
	    [delta_hat delta_hat_2]

		%Compute standard errors;
		[g2 Omega2]=moment_conditions(delta_hat_2,data,1,group_fx,characteristic);
		[~,~,~,~,~,~,G]=lsqnonlin(@(x)moment_conditions(x,data,0,group_fx,characteristic),delta_hat_2,[],[],...
						optimset('Display','off','MaxIter',0,'MaxFunEvals',0));
		C=inv(G'*inv(Omega2)*G)/length(s);
		SE=sqrt(diag(C));
		[delta_hat_2 SE]
		J_hat_2 = J_hat_2*length(data(:,1))

	%Compute GMM-implied moments and cov matrix;

        %Moments to match in deconvolution;
	    m_hat=get_moments_gmm(delta_hat_2,data,group_fx,characteristic,0);
	    [~,~,~,~,~,~,dm]=lsqnonlin(@(x)get_moments_gmm(x,data,group_fx,characteristic,0),delta_hat_2,[],[],optimset('MaxIter',0,'MaxFunEvals',0));
	    V_m=dm*C*(dm');
	    V_m

        %Moments to report in paper;
	    m_hat_full=get_moments_gmm(delta_hat_2,data,group_fx,characteristic,1);
	    [~,~,~,~,~,~,dm_full]=lsqnonlin(@(x)get_moments_gmm(x,data,group_fx,characteristic,1),delta_hat_2,[],[],optimset('MaxIter',0,'MaxFunEvals',0));
	    V_m_full=dm_full*C*(dm_full');
	    m_hat_se = sqrt(diag(V_m_full));
	    [m_hat_full m_hat_se]

        %Unpack parameter estimates to use in deconvolution;
        delta=delta_hat_2;
        delta_se=SE;
	    l=1;
	    mu=delta(l); mu_se=delta_se(l); l=l+1;
	    sigma_xi=exp(delta(l)); l=l+1;
        beta=delta(l); beta_se=delta_se(l); l=l+1;
	    sigma_psi=0;
	    if group_fx==1;
            sigma_psi=exp(delta(l));
	    end;
        sigma=sqrt((sigma_psi^2)+(sigma_xi^2));
        if isequal(characteristic,'race')==1;
            mu=exp(mu);
            sigma=sqrt(((sigma_xi^2)*(sigma_psi^2))+((mu^2)*(sigma_psi^2))+(sigma_xi^2));
        end;

	    % Table 3 results
	    l = 1;
	    if isequal(characteristic,'race')==1;
	    	mu = m_hat_full(1);
	    	mu_se = m_hat_se(1);
	    	l=l+1;
	    end
	    if group_fx == 0;
	    	sigv = m_hat_full(l);
	    	sigv_se = m_hat_se(l);
	 		l=l+1;
	    	sigeta = 0;
	    	sigeta_se = 0;
	    	sigxi = 0;
	    	sigxi_se = 0;
	    	mean_theta = m_hat_full(l);
	    	mean_theta_se = m_hat_se(l);
	    	l=l+1;
	    	sd_theta = m_hat_full(l);
	    	sd_theta_se = m_hat_se(l);
	    	within_share = 0;
	    	within_share_se = 0;
	    else
	    	sigv = 0;
	    	sigv_se = 0;
	    	sigxi = m_hat_full(l);
	    	sigxi_se = m_hat_se(l);
	    	l=l+1;
	    	sigeta = m_hat_full(l);
	    	sigeta_se = m_hat_se(l);
	    	l=l+1;
	    	mean_theta = m_hat_full(l);
	    	mean_theta_se = m_hat_se(l);
	    	l=l+1;
	    	sd_theta = m_hat_full(l);
	    	sd_theta_se = m_hat_se(l);
	    	l=l+1;
	    	within_share = m_hat_full(l);
	    	within_share_se = m_hat_se(l);
	    end;
	    tab3 = [beta; beta_se; mu; mu_se; sigv; sigv_se; sigeta; sigeta_se; sigxi; sigxi_se; J_hat_2];
	    tab3 = [tab3; mean_theta; mean_theta_se; sd_theta; sd_theta_se; within_share; within_share_se];
	    tab3

	    % Only proceed if GMM is well behaved
	    if sum(sum(isnan(V_m))) == 0 && (((within_share >= .01) && (within_share <= .99)) || group_fx == 0)

			%Construct standardized resid to deconvolve;
			v_hat=theta_hat./(s.^(beta));
		    if isequal(characteristic,'gender')==1;
		        v_hat=(theta_hat - mu)./(s.^(beta));
		    end;
			s_v=s.^(1-beta);
			data_decon=[d v_hat s_v];

		    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
		    %%%%%%% DECONVOLUTION %%%%%%%%%%%%
		    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

			%%%Determine supports;

	        %Compute estimates of each component;
	        psi_hat=zeros(length(v_hat),1);
	        xi_hat=v_hat;
	        if isequal(characteristic,'race')==1;
	            psi_hat=ones(length(v_hat),1);
	        end;
	        if group_fx==1;
				psi_hat=zeros(length(v_hat),1);
				w=ones(length(v_hat),1);
				for j=1:length(unique(d));
					w_j=w(d==j);
					wsum=sum(w_j);
					w_j=w_j/wsum;
	                if isequal(characteristic,'race')==1;
					    psi_j=sum(w_j.*v_hat(d==j))/mu;
	                end;
	                if isequal(characteristic,'gender')==1;
					    psi_j=sum(w_j.*v_hat(d==j));
	                end;
					psi_hat=psi_hat+(d==j)*psi_j;
				end;
	            if isequal(characteristic,'race')==1;
	                xi_hat=v_hat./psi_hat;
	            end;
	            if isequal(characteristic,'gender')==1;
	                xi_hat=v_hat - psi_hat;
	            end;
	        end;

			%%%Support limits;
	        if isequal(characteristic,'race')==1;
	                mu_xi_hat=m_hat(1);
	                sigma_xi_hat=m_hat(2);
	                sigma_psi_hat=0;
	                if group_fx==1;
	                    sigma_psi_hat=m_hat(3);
	                end;
	                supp_psi_min_1=0;
	                supp_psi_min_2=0;
	                supp_psi_min_cap=0;
	                supp_psi_max_1=max(psi_hat);
	                supp_psi_max_2=1+5*sigma_psi_hat;
	                supp_psi_max_cap=1+7*sigma_psi_hat;
	                supp_xi_min_1=0;
	                supp_xi_min_2=0;
	                supp_xi_min_cap=0;
	                supp_xi_max_1=max(xi_hat);
	                supp_xi_max_2=mu_xi_hat+5*sigma_xi_hat;
	                supp_xi_max_cap=mu_xi_hat+7*sigma_xi_hat;
	        end;
	        if isequal(characteristic,'gender')==1;
	                mu_xi_hat=0;
	                sigma_xi_hat=m_hat(1);
	                sigma_psi_hat=0;
	                if group_fx==1;
	                    sigma_psi_hat=m_hat(2);
	                end;
	                supp_psi_min_1=min(psi_hat);
	                supp_psi_min_2=-5*sigma_psi_hat;
	                supp_psi_min_cap=-7*sigma_psi_hat;
	                supp_psi_max_1=max(psi_hat);
	                supp_psi_max_2=5*sigma_psi_hat;
	                supp_psi_max_cap=7*sigma_psi_hat;
	                supp_xi_min_1=min(xi_hat);
	                supp_xi_min_2=-5*sigma_xi_hat;
	                supp_xi_min_cap=-7*sigma_xi_hat;
	                supp_xi_max_1=max(xi_hat);
	                supp_xi_max_2=5*sigma_xi_hat;
	                supp_xi_max_cap=7*sigma_xi_hat;
	        end;
	        supp_psi_min=max(min(supp_psi_min_1,supp_psi_min_2),supp_psi_min_cap);
	        supp_psi_max=min(max(supp_psi_max_1,supp_psi_max_2),supp_psi_max_cap);
	        supp_xi_min=max(min(supp_xi_min_1,supp_xi_min_2),supp_xi_min_cap);
	        supp_xi_max=min(max(supp_xi_max_1,supp_xi_max_2),supp_xi_max_cap);

	        if isequal(model,'lognormal')==1;
				supp_xi_max=2;
			end;    

			% Check whether empirical min max binds
			[min(v_hat) supp_xi_min]    
			[max(v_hat) supp_xi_max]    
			
			%%%Construct support;
			supp_xi=(supp_xi_min:((supp_xi_max-supp_xi_min)/(supp_pts-1)):supp_xi_max)';
			M_xi=length(supp_xi);	
			supp_psi=(supp_psi_min:((supp_psi_max-supp_psi_min)/(supp_pts-1)):supp_psi_max)';
			if group_fx==0;
				supp_psi=1;
	            if isequal(characteristic,'gender')==1;
	                supp_psi=0;
	            end;
				T_psi_grid=1;
				c_psi_grid=0;
			end;
			M_psi=length(supp_psi);		
			
		%%%%Estimate model;
		tabf4 = zeros(12,3);

		if isequal(model, 'lognormal')==1;

			%%%Log normal
			logmean = log(m_hat(1)^2/(m_hat(2)^2 + m_hat(1)^2)^0.5);
			sig = (log(m_hat(2)^2/m_hat(1)^2 + 1))^0.5;
			pd = makedist('Lognormal','mu',logmean,'sigma',sig);
			g_xi = pdf(pd,supp_xi);
			g_psi=1;

		elseif isequal(model, 'spline')==1

			%%%Loop over values of penalty parameters;
			T_xi=[];
			T_psi=[];
			c_xi=[];
			c_psi=[];
			alpha_hat=[];
			m_hat_model=[];
			logL=[];
			g_xi=[];
			g_psi=[];
			Q_xi=[];
			Q_psi=[];
			J_m=Inf;
			counter=1;

			delete(gcp('nocreate')); %delete the current pool 
			nworker = str2num(getenv('SLURM_CPUS_PER_TASK'));
			if isempty(nworker)
				nworker = str2num(getenv('PBS_NUM_PPN'));
			end;
			local = parcluster();
			local.NumWorkers = nworker;
			local.parpool(nworker);

			% Spline params
			for k=1:length(T_xi_grid);

				for m=1:length(T_psi_grid);

					%Calculate Q matrix using R natural spline basis command);
					T_xi_curr=T_xi_grid(k);
					T_psi_curr=T_psi_grid(m);
					spline_info=[supp_xi T_xi_curr*ones(M_xi,1) ones(M_xi,1)];
					csvwrite(['code/matlab_support/spline_info' num2str(it) '.csv'],spline_info);
					status=system('R CMD BATCH --no-save code/matlab_support/spline_basis.R logs/spline_basis.Rout');
					Q_xi_curr=csvread(['code/matlab_support/Q' num2str(it) '.csv']);
					if group_fx==1;
						spline_info=[supp_psi T_psi_curr*ones(M_psi,1) ones(M_psi,1)];
						csvwrite(['code/matlab_support/spline_info' num2str(it) '.csv'],spline_info);
						status=system('R CMD BATCH --no-save code/matlab_support/spline_basis.R logs/spline_basis.Rout');
					end;
					Q_psi_curr=csvread(['code/matlab_support/Q' num2str(it) '.csv']);
					delete(['code/matlab_support/Q' num2str(it) '.csv']);
					delete(['code/matlab_support/spline_info' num2str(it) '.csv']);

					% penalty parameters
					combs = combvec(c_xi_grid,c_psi_grid).';
					Js = zeros(length(combs),1);
					logLs = zeros(length(combs));
					alphas = zeros(length(combs),T_xi_curr-isequal(characteristic,'gender')+group_fx*(T_psi_curr-1));
					gs = zeros(length(combs),length(supp_xi));
					psis = zeros(length(combs),length(supp_psi));
					starts = randn(T_xi_curr-isequal(characteristic,'gender')+group_fx*(T_psi_curr-1),length(combs));
					
					parfor comb=1:length(combs)
					
						%Define current parameter values;
						c_xi_curr=combs(comb,1); 
						c_psi_curr=combs(comb,2); 

						%Maximize likelihood;
						alpha_0=starts(:,comb);
						[alpha_curr logL]=fminunc(@(x)likelihood(x,data_decon,Q_xi_curr,supp_xi,c_xi_curr,Q_psi_curr,supp_psi,c_psi_curr,group_fx,characteristic),alpha_0,options_fmin);

						%Calculate fit of moments;
						[logL_curr g_xi_curr g_psi_curr]=likelihood(alpha_curr,data,Q_xi_curr,supp_xi,c_xi_curr,Q_psi_curr,supp_psi,c_psi_curr,group_fx,characteristic);
						m_hat_curr=get_model_moments(supp_xi,g_xi_curr,0);
                        if isequal(characteristic,'gender')==1;
                            m_hat_curr=m_hat_curr(2);
                        end;
						if group_fx==1;
							m_psi_curr=get_model_moments(supp_psi,g_psi_curr,0);
							m_hat_curr=[m_hat_curr' m_psi_curr(2)]';
						end;
						Js(comb)=((m_hat - m_hat_curr)')*inv(V_m)*(m_hat - m_hat_curr);
						logLs(comb)=logL;
						alphas(comb,:) = alpha_curr;
						gs(comb,:) = g_xi_curr;
						psis(comb,:) = g_psi_curr;
					end;

					% Get best from this loop
					[J_curr, minidx] = min(Js)

					%Save current parameter values if they yield an improved fit;
					if J_curr<J_m;

						T_xi=T_xi_curr;
						T_psi=T_psi_curr;
						c_xi=combs(minidx,1);
						c_psi=combs(minidx,2);
						Q_xi=Q_xi_curr;
						Q_psi=Q_psi_curr;
						J_m=J_curr;
						alpha_hat=alphas(minidx,:).';
						logL=logLs(minidx);
						g_xi=gs(minidx,:).';
						g_psi=psis(minidx,:).';

					end;

					% Save results of grid search to visualize
					grid_results = zeros(length(combs),4);	
					for c=1:length(combs);
						grid_results(c,1)=combs(c,1); 
						grid_results(c,2)=combs(c,2); 
						grid_results(c,3)=Js(c); 
						grid_results(c,4)=logLs(c); 
					end;
				end;
			end;

			% Close the pool
			delete(gcp('nocreate'))	

			% Report chosen penalties
			T_xi
			T_psi
			c_xi
			c_psi

			%Calculate variance matrix of estimates;

				%Penalized hessian;
				[alpha_temp logL_temp exitflag output G H1]=fminunc(@(x)likelihood(x,data_decon,Q_xi,supp_xi,c_xi,Q_psi,supp_psi,c_psi,group_fx,characteristic),alpha_hat,optimset('MaxIter',0,'MaxFunEvals',0));

				%Unpenalized hessian and likelihood value;
				[alpha_temp logL exitflag output G H2]=fminunc(@(x)likelihood(x,data_decon,Q_xi,supp_xi,0,Q_psi,supp_psi,0,group_fx,characteristic),alpha_hat,optimset('MaxIter',0,'MaxFunEvals',0));

				%Variance matrix;
				V=inv(H1)*H2*inv(H1);

			%%%%Report results;

			%Likelihood value;
			logL

			%Comparison of GMM and model-based moments;
			J_m

			%Delta method for functions of interest;

				%Values;
				f_hat=delta_method(alpha_hat,data,Q_xi,supp_xi,Q_psi,supp_psi,mu,beta,group_fx,characteristic);

				%Gradients;
				[~,~,~,~,~,~,df]=lsqnonlin(@(x)delta_method(x,data,Q_xi,supp_xi,Q_psi,supp_psi,mu,beta,group_fx,characteristic),alpha_hat,[],[],optimset('MaxIter',0,'MaxFunEvals',0));

		
				%Delta-method SEs;
				SE_f=sqrt(diag(df*V*(df')));
				
				%Show estimates;
				[f_hat SE_f]
			
			tabf4(1:length(f_hat),1) = f_hat;
			tabf4(1:length(SE_f),2) = SE_f;
		end;

		%%%%Change of variables to get distribution of theta;
		[supp_theta g_theta]=get_g_theta(supp_xi,g_xi,supp_psi,g_psi,s,mu,beta,characteristic);

		%Export distribution results;

		%xi distribution;
		g_xi=g_xi/sum(g_xi);
		g_xi_dens=g_xi/((supp_xi_max-supp_xi_min)/(supp_pts-1));
		results_xi=[supp_xi g_xi_dens mu*ones(M_xi,1) beta*ones(M_xi,1)];

		%psi distribution;
		g_psi=g_psi/sum(g_psi);
		g_psi_dens=g_psi/((supp_psi_max-supp_psi_min)/(supp_pts-1));
		results_psi=[supp_psi g_psi_dens beta*ones(M_psi,1)];

		%theta distribution;
		g_theta=g_theta/sum(g_theta);
		g_dens_theta=g_theta/((max(supp_theta)-min(supp_theta))/(length(supp_theta)-1));
		results_theta=[supp_theta g_dens_theta];

	 	%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
	    %%%%%%% PARAMETRIC BOOTSTRAP %%%%%%
	    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

	    if (isempty(it) && (isequal(model,'lognormal')== 0))
		    %This section conducts a parametric bootstrap to compute standard
		    %errors on the estimates in Table F.4;

		    %Results storage;
		    bs_results=zeros(B,length(f_hat));

		    %Optimization options;
		    options_bs=struct('Display','off','MaxFunEvals',100000,'MaxIter',500,'GradObj','off','TolFun',1e-6,'UseParallel',false);

		    % Starting values
			starts = randn(T_xi_curr-isequal(characteristic,'gender')+group_fx*(T_psi_curr-1),B);

			delete(gcp('nocreate')); %delete the current pool 
			nworker = str2num(getenv('SLURM_CPUS_PER_TASK'));
			if isempty(nworker)
				nworker = str2num(getenv('PBS_NUM_PPN'));
			end;
			local = parcluster();
			local.NumWorkers = nworker;
			local.parpool(nworker);

		    %Loop over bootstrap trials;
		    parfor b=1:B;

		        %Compute bootstrap estimate of G;

		            %Between component;
		            N=length(d);
		            J=length(unique(d));
		            psi=zeros(N,1);
					psi_draw=mnrnd(1,g_psi',J);
					psi_j=sum(repmat(supp_psi',[J 1]).*psi_draw,2);
					for j=1:J;
						psi=psi+psi_j(j)*(d==j);
					end;

					%Within component;
					xi=sum(repmat(supp_xi',[N 1]).*mnrnd(1,g_xi',N),2);

		            %Draw observations;
		            v_bs=psi+xi;
		            if isequal(characteristic,'race')==1;
		                v_bs=psi.*xi;
		            end;
				    v_hat_bs=v_bs+s_v.*randn(N,1);
				    data_decon_bs=[d v_hat_bs s_v];

				    %Reestimate G;
		            [alpha_bs logL_bs]=fminunc(@(x)likelihood(x,data_decon_bs,Q_xi,supp_xi,c_xi,Q_psi,supp_psi,c_psi,group_fx,characteristic),alpha_hat + starts(:,b),options_bs);

		        %Calculate moments of interest;
		        f_hat_b=delta_method(alpha_bs,data,Q_xi,supp_xi,Q_psi,supp_psi,mu,beta,group_fx,characteristic);
		        bs_results(b,:)=f_hat_b';
		    end;

			% Close the pool
			delete(gcp('nocreate'))	

	        [f_hat SE_f std(bs_results)'];
			tabf4(1:length(SE_f),3) = std(bs_results)';
			tabf4
		end;
	else
		[results_xi results_psi results_theta tabf4] = deal(0);
	end;




