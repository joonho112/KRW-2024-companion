function [g V] = moment_conditions(delta,data,get_cov,group_fx,characteristic);

	%Unpack data;
	l=1;
	d=data(:,l); l=l+1;
	theta_hat=data(:,l); l=l+1;
	s=data(:,l);
	N=length(s);

	%Unpack parameters;
	l=1;
	mu=delta(l); l=l+1;
	sigma_xi=exp(delta(l)); l=l+1;
    beta=delta(l); l=l+1;
	sigma_psi=0;
	if group_fx==1;
        sigma_psi=exp(delta(l));
	end;
    sigma=sqrt((sigma_psi^2)+(sigma_xi^2));
    if isequal(characteristic,'race')==1;
        mu=exp(mu);
        sigma=sqrt(((sigma_xi^2)*(sigma_psi^2))+((mu^2)*(sigma_psi^2))+(sigma_xi^2));
    end;

	%Form standardized resid;
    if isequal(characteristic,'race')==1;
	    v_hat=theta_hat./(s.^beta);
        s_v=s.^(1-beta);
	    r=(v_hat-mu)./sqrt((sigma^2)+(s_v.^2));
    end;
    if isequal(characteristic,'gender')==1;
        v_hat=(theta_hat - mu)./(s.^(beta));
        s_v=s.^(1-beta);
	    r=v_hat./sqrt((sigma^2)+(s_v.^2));
    end;

	%Form moment conditions;
    g_i=[r (r.*s) (r.^2-1) ((r.^2-1).*s)];

    %Form group-level moment conditions;
	if group_fx==1;

		D=dummyvar(d);
		P_D=D*inv(D'*D)*D';
		n=D*(sum(D,1)');
		w=ones(N,1);
        wsum=(P_D*w).*n;
		w=w./wsum;
        v_bar=(P_D*(w.*v_hat)).*n;
        s_bar=(P_D*(w.*s)).*n;

        if isequal(characteristic,'race')==1;
            mu_vbar=mu;
		    V_vbar=(((1+(sigma_psi^2))*(sigma_xi^2))*((P_D*(w.^2)).*n))+((sigma_psi^2)*(mu^2))+((P_D*((w.^2).*(s.^(2*(1-beta))))).*n);
        end;
        if isequal(characteristic,'gender')==1;
            mu_vbar=0;
            V_vbar=(sigma_psi^2)+((sigma_xi^2)./n)+((P_D*(s_v.^2))./n);
        end;
        g_i=[g_i (((v_bar-mu_vbar).^2)-V_vbar) ((((v_bar-mu_vbar).^2)-V_vbar).*s_bar)];

	end;
	g=mean(g_i)';

	%If desired, form covariance of moment conditions;
	V=[];
	if get_cov==1;

		V=zeros(length(g(1,:)),length(g(1,:)));
		if group_fx==0;
			for i=1:N;
				g_temp=g_i(i,:)';
				V=V+(1/N)*(g_temp*(g_temp'));
			end;
		end;
		if group_fx==1;
			for i=1:N;
				for j=1:N;
					if d(i)==d(j);
						g_temp_i=g_i(i,:)';
						g_temp_j=g_i(j,:)';
						V=V+(1/N)*(g_temp_i*(g_temp_j'));
					end;
				end;
			end;
		end;

	end;
	