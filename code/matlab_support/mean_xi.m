function [E] = mean_xi(alpha_minus,alpha_star,Q,supp);


	%%%%Unpack parameters;
	T=length(Q(1,:));
	alpha=[alpha_minus' alpha_star]';

	%%%%Calculate priors;
	g=exp(Q*alpha - logsumexp(Q*alpha));

	%%%%Calculate diff between mean and 1;
	E=(sum(supp.*g)/sum(g));