function [logL g_xi g_psi] = likelihood(omega,data,Q_xi,supp_xi,c_xi,Q_psi,supp_psi,c_psi,group_fx,characteristic);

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

	%%%%Loop over groups;
	P_tilde=zeros(J,1);
	for j=1:J;

		%Extract data for this group;
		y_j=y(d==j);
		s_j=s(d==j);
		n_j=length(y_j);

		%Loop over psi support points;
		P_hat=zeros(M_psi,1);
		for l=1:M_psi;

			%Group effect:
			psi=supp_psi(l);

			%Construct conditional probability matrix;
			xi=repmat(supp_xi',[n_j 1]);
			Y=repmat(y_j,[1 M_xi]);
			S=repmat(s_j,[1 M_xi]);
            if isequal(characteristic,'race')==1;
			    P=(1./S).*normpdf((Y-(psi*xi))./S);
            end;
            if isequal(characteristic,'gender')==1;
			    P=(1./S).*normpdf((Y-psi-xi)./S);
            end;
			L=P*g_xi;

			%Construct overall likelihood conditional on psi;
			P_hat(l,1)=prod(L);


		end;

		%Construct likelihood integrating out psi;
		P_tilde(j,1)=P_hat'*g_psi;



	end;


	%%%%Compute final objective;
	logL=-(sum(log(P_tilde)) - c_xi*sqrt(alpha_xi'*alpha_xi) - c_psi*sqrt(alpha_psi'*alpha_psi));