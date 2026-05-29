function [m] = get_moments(y,s);

	%Mean;
	mu=mean(y);
	m=mu;

	%Overall standard deviation;
	sigma = sqrt(mean( (y - mu).^2 - s.^2));
	m=[m; sigma];