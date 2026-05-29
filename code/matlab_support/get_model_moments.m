function [m] = get_model_moments(supp,g,higher_moments);

	%Mean;
	mu=sum(supp.*g)/sum(g);
	m=mu;

	%Std dev;
	sigma=sqrt(sum(((supp-mu).^2).*g)/sum(g));
	m=[m; sigma];

	%Higher moments;
	if higher_moments==1;

		for k=3:4;
			mu_k = sum((((supp - mu)/sigma).^k).*g)/sum(g);
			if k==4;
				mu_k = mu_k - 3;
			end;
			m=[m; mu_k];
		end;

	end;