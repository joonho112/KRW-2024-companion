function [m] = get_moments_gmm(delta,data,group_fx,characteristic,extra_moments);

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

    %Extra moments to add if desired;
    m_extra=[];
    if extra_moments==1;

        if isequal(characteristic,'race')==1;

            E_theta = mu*mean(s.^(beta));
            E_theta_2 = mean(s.^(2*beta))*((sigma^2)+(mu^2));
            within_share=(((sigma_psi^2)+1)*(sigma_xi^2))/(((sigma_psi^2)*(sigma_xi^2))+((sigma_psi^2)*(mu^2))+(sigma_xi^2));

        end;

        if isequal(characteristic,'gender')==1;

            E_theta = mu;
            E_theta_2 = (mu^2)+((sigma^2)*mean(s.^(2*beta)));
            within_share=(sigma_xi^2)/(sigma^2);

        end;
         
        m_extra=[E_theta sqrt(E_theta_2 - (E_theta^2))]';

        if group_fx==1;

            m_extra=[m_extra' within_share]';
            
        end;

    end;

    %Construct vector of moments to report;
    m=[];
    if isequal(characteristic,'race')==1;

        m=mu;

    end;
    m=[m' sigma_xi]';
    if group_fx==1;

        m=[m' sigma_psi]';

    end;
    m=[m' m_extra']';

