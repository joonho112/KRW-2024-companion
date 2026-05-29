function [E_theta E_theta2 lci uci E_sbar_psi lci_sbar_psi uci_sbar_psi Pi_theta Pi_sq_theta Pi_psi Pi_xi Pi_sbar_psi]=get_posteriors(data,supp_xi,g_xi,supp_psi,g_psi,mu,beta,group_fx,simulate,characteristic,R);

	%Unpack data;
	l=1;
	d=data(:,l); l=l+1;
	y=data(:,l); l=l+1;
	s=data(:,l);
	N=length(y);
	J=length(unique(d));
	M_xi=length(supp_xi);
	M_psi=length(supp_psi);

	%Initialize matrices for group model;
	E_sbar_psi=[];
	lci_sbar_psi=[]; 
	uci_sbar_psi=[];
	Pi_psi=[];
	Pi_xi=[];
	Pi_sbar_psi=[];


	%For one-level model, do analytical integration;
	if (group_fx==0) && (simulate==0);


		%Compute posterior distribution for v for each unit;
		M=M_xi;
		supp=supp_xi;
		S_V=repmat(s.^(1-beta),[1 M]);
		V=repmat(supp',[N 1]);
		Y=repmat((y-(mu*isequal(characteristic,'gender')))./(s.^beta),[1 M]);
		f=((1./S_V).*normpdf((Y - V)./S_V)).*(repmat(g_xi',[N 1]));
		f_post=f./repmat(sum(f,2),[1 M]);

		%Get posterior means;
		S=repmat(s,[1 M]);
		E_V=sum(V.*f_post,2);
		E_V2=sum((V.^2).*f_post,2);
		E_theta=(mu*isequal(characteristic,'gender'))+(s.^beta).*E_V;
		E_theta2=((s.^(beta*2)).*E_V2)+isequal(characteristic,'gender')*((mu^2)+(2*mu*((s.^beta).*E_V)));

		%Posterior CI
		f_post_cs = cumsum(f_post,2);
		[~, lcii] = max(f_post_cs > 0.05,[],2);
		[~, ucii] = max(f_post_cs > 0.95,[],2);
		lci = (isequal(characteristic,'gender')*mu)+(s.^beta).*supp(lcii);
		uci = (isequal(characteristic,'gender')*mu)+(s.^beta).*supp(ucii);

		%Get pairwise probabilities;
		Pi_theta=zeros(N,N);
		Pi_sq_theta=zeros(N,N);
		for i=1:N;
			for j=1:N;
				if (i~=j);
					theta_i=(isequal(characteristic,'gender')*mu)+(s(i)^beta)*supp;
					theta_j=(isequal(characteristic,'gender')*mu)+(s(j)^beta)*supp;
					Theta_i=repmat(theta_i,[1 M]);
					Theta_j=repmat(theta_j',[M 1]);
					F=repmat(f_post(i,:)',[1 M]).*repmat(f_post(j,:),[M 1]);
					Pi_theta(i,j)=sum(sum((Theta_i>Theta_j).*F));
					Pi_sq_theta(i,j)=sum(sum((((Theta_i - Theta_j).*(Theta_i>Theta_j)).^2).*F));
				end;
			end;

		end;

	end;



	%For two-level model, do integration by simulation;
	if (group_fx==1) || (simulate==1);

		%Storage matrices;
		L=zeros(N,R);
		xi=zeros(N,R);
		psi=zeros(N,R);
		s_bar=zeros(N,R);
		xi_bar=zeros(N,R);

		delete(gcp('nocreate')); %delete the current pool 
		nworker = str2num(getenv('SLURM_CPUS_PER_TASK'));
		if isempty(nworker)
			nworker = str2num(getenv('PBS_NUM_PPN'));
		end;
		local = parcluster();
		local.NumWorkers = nworker;
		local.parpool(nworker);

		seeds = randi(R,1,R);

		%Loop over sims;
		parfor r=1:R;
			% correct RNG
			rng(seeds(r), 'twister');	

			%Draw sample of xi's for this sim;
			xi_draw=mnrnd(1,g_xi',N);
			tmp_xi=sum(repmat(supp_xi',[N 1]).*xi_draw,2);
			xi(:,r)=tmp_xi;

			%Draw sample of psi's for this sim;
			psi_draw=mnrnd(1,g_psi',J);
			psi_j=sum(repmat(supp_psi',[J 1]).*psi_draw,2);

			%Loop over groups;
			if group_fx==1;
				for j=1:J;

					%Assign psi for each group;
					psi(:,r)=psi(:,r)+(d==j)*psi_j(j);
					s_bar(:,r)=s_bar(:,r)+(d==j)*mean(s(d==j).^beta);

					%Calculate likelihood for this group in this sim;
					y_j=y(d==j,:);
					s_j=s(d==j,:);
					n_j=length(y_j);
					xi_j=tmp_xi(d==j);
					v_j=(y_j-(mu*isequal(characteristic,'gender')))./(s_j.^beta);
					s_v_j=s_j.^(1-beta);
                    if isequal(characteristic,'race')==1;
					    L_j=prod((1./s_v_j).*normpdf((v_j - (xi_j*psi_j(j)))./s_v_j));
                    end;
                    if isequal(characteristic,'gender')==1;
					    L_j=prod((1./s_v_j).*normpdf((v_j - xi_j - psi_j(j))./s_v_j));
                    end;

					%Assign this likelihood to all units in the group for this sim;
					L(:,r)=L(:,r)+(d==j)*L_j;

				end;
			end;
			if group_fx==0;
			
				psi(:,r)=ones(N,1)*isequal(characteristic,'race');
				v=(y-(mu*isequal(characteristic,'gender')))./(s.^beta);
				s_v=s.^(1-beta);
				L(:,r)=(1./s_v).*normpdf((v - (xi(:,r)))./s_v);

			end;
		end;
		delete(gcp('nocreate'));


		%%%%%%Calculate posterior means for each random effect;
        if isequal(characteristic,'race')==1;
            theta=repmat(s.^beta,[1 R]).*psi.*xi;
        end;
        if isequal(characteristic,'gender')==1;
            theta=mu+(repmat(s.^beta,[1 R]).*(psi+xi));
        end;
		E_theta=sum(theta.*L,2)./sum(L,2);
		E_theta2=sum((theta.^2).*L,2)./sum(L,2);
		E_psi=sum(psi.*L,2)./sum(L,2);
		E_xi=sum(xi.*L,2)./sum(L,2);
		E_sbar_psi=sum((s_bar.*psi).*L,2)./sum(L,2);

   		post_pcts = zeros(N,2);
		post_pcts_sbar_psi = zeros(N,2);
		for n=1:N;
			post_pcts(n,:) = wprctile(theta(n,:),[2.5 97.5],L(n,:));
			post_pcts_sbar_psi(n,:) = wprctile(s_bar(n,:).*psi(n,:),[2.5 97.5],L(n,:));
    		end;
		lci=post_pcts(:,1);
		uci=post_pcts(:,2);
		lci_sbar_psi=post_pcts_sbar_psi(:,1);
		uci_sbar_psi=post_pcts_sbar_psi(:,2);
	
		%%%%%Calculate Pi_ij matrix;
		Pi_theta=zeros(N,N);
    	Pi_sq_theta=zeros(N,N);
		Pi_psi=zeros(N,N);
		Pi_xi=zeros(N,N);
		Pi_sbar_psi=zeros(N,N);
		for i=1:N;
			for j=1:N;

				%Extract random fx for these units;
				theta_i=theta(i,:)';
				theta_j=theta(j,:)';
				xi_i=xi(i,:)';
				xi_j=xi(j,:)';
				psi_i=psi(i,:)';
				psi_j=psi(j,:)';
				s_bar_i=s_bar(i,:)';
				s_bar_j=s_bar(j,:)';

				%Compute likelihood for each sim for this pair;
				L_ij=(L(i,:).*L(j,:))';
				if (d(i)==d(j)) && (group_fx==1);
					L_ij=L(i,:)';
				end;

				%Compute posterior probabilities of random effect orderings;
				Pi_theta(i,j)=sum((theta_i>theta_j).*L_ij)/sum(L_ij);
				Pi_sq_theta(i,j)=sum(((max(theta_i-theta_j,0)).^2).*L_ij)/sum(L_ij);
				Pi_xi(i,j)=sum((xi_i>xi_j).*L_ij)/sum(L_ij);
				Pi_psi(i,j)=sum((psi_i>psi_j).*L_ij)/sum(L_ij);
				Pi_sbar_psi(i,j)=sum(((s_bar_i.*psi_i)>(s_bar_j.*psi_j)).*L_ij)/sum(L_ij);

			end;
		end;
	end;

	
