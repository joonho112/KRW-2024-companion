function [f] = delta_method(omega,data,Q_xi,supp_xi,Q_psi,supp_psi,mu,beta,group_fx,characteristic);

	%%%Unpack data;
	l=1;
	d=data(:,l); l=l+1;
	y=data(:,l); l=l+1;
	s=data(:,l);
	N=length(y);
	J=length(unique(d));

	%%%%Unpack dimensions;
	T_xi=length(Q_xi(1,:));
	M_xi=length(Q_xi(:,1));
	if group_fx==0;
		T_psi=1;
		M_psi=1;
	end;
	if group_fx==1;
		T_psi=length(Q_psi(1,:));
		M_psi=length(Q_psi(:,1));
	end;

	%Unpack parameters;
	l=1;
	alpha_xi=omega(l:(l+T_xi-1-isequal(characteristic,'gender'))); l=l+T_xi-isequal(characteristic,'gender');
    if isequal(characteristic,'gender')==1;
        alpha_star=fsolve(@(x)mean_xi(alpha_xi,x,Q_xi,supp_xi),0,optimset('Display','off','TolFun',1e-11));
        alpha_xi=[alpha_xi' alpha_star]';
    end;
	alpha_psi=0;
	if group_fx==1;
		alpha_psi=omega(l:end);
        mean_target=0;
        if isequal(characteristic,'race')==1;
            mean_target=1;
        end;
		alpha_star=fsolve(@(x)mean_xi(alpha_psi,x,Q_psi,supp_psi)-mean_target,0,optimset('Display','off','TolFun',1e-11));
		alpha_psi=[alpha_psi' alpha_star]';
	end;

	%%%%Calculate mixing densities;
	g_xi=exp(Q_xi*alpha_xi - logsumexp(Q_xi*alpha_xi));
	if group_fx==0;
		supp_psi=isequal(characteristic,'race');
		g_psi=1;
	end;
	if group_fx==1;
		g_psi=exp(Q_psi*alpha_psi - logsumexp(Q_psi*alpha_psi));
	end;

    
	%%%%%Calculate functions of interest;

		%%%%Results storage;
		f=[];

		%%%%Moments of xi distribution;
		m=get_model_moments(supp_xi,g_xi,1);
		f=[f; m];

		%%%%Moments of psi distribution;
		if group_fx==1;
			m=get_model_moments(supp_psi,g_psi,1);
			f=[f; m];
		end;

		%%%%Moments of theta distribution;
		[supp_theta g_theta]=get_g_theta(supp_xi,g_xi,supp_psi,g_psi,s,mu,beta,characteristic);
		m=get_model_moments(supp_theta,g_theta,1);
		f=[f; m];