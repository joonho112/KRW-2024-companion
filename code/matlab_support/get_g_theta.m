function [supp_theta g_theta] = get_g_theta(supp_xi,g_xi,supp_psi,g_psi,s,mu,beta,characteristic);

	%Get highest and lowest possible values of theta;
	N=length(s);
	supp_pts_xi=length(supp_xi);
	supp_pts_psi=length(supp_psi);
	S_beta=repmat(reshape(s.^beta,[N 1 1]),[1 supp_pts_xi supp_pts_psi]);
	Xi=repmat(reshape(supp_xi,[1 supp_pts_xi 1]),[N 1 supp_pts_psi]);
	Psi=repmat(reshape(supp_psi,[1 1 supp_pts_psi]),[N supp_pts_xi 1]);
    if isequal(characteristic,'race')==1;
	    Supp_big=S_beta.*Xi.*Psi;
    end;
    if isequal(characteristic,'gender')==1;
	    Supp_big=mu+(S_beta.*(Xi+Psi));
    end;
	supp_theta_max=max(Supp_big(:));
	supp_theta_min=min(Supp_big(:));


	%Get support grid for theta;
	supp_pts_theta = 250;
	supp_theta=(supp_theta_min:((supp_theta_max-supp_theta_min)/(supp_pts_theta-1)):supp_theta_max)';

	%Compute conditional distributions of theta for each value of s;
	G=zeros(length(supp_theta),length(s));
	for t=1:length(s);

		for m=1:length(supp_xi);
		
			for l=1:length(supp_psi);

                if isequal(characteristic,'race')==1;
				    val=(s(t)^beta)*supp_xi(m)*supp_psi(l);
                end;
                if isequal(characteristic,'gender')==1;
				    val=mu+((s(t)^beta)*(supp_xi(m)+supp_psi(l)));
                end;

				diffs=abs(val-supp_theta);
				mindiff=min(diffs);
				G(:,t)=G(:,t)+g_xi(m)*g_psi(l)*(diffs==mindiff);

			end;

		end;

	end;

	%Average to get marginal;
	g_theta=mean(G,2);
	g_theta=g_theta/sum(g_theta);


	