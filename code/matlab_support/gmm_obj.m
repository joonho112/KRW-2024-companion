function [J] = gmm_obj(delta,data,W,group_fx,characteristic);



	%Compute moment conditions;
	g=moment_conditions(delta, data,0,group_fx,characteristic);

	%Form GMM objective;
	N=length(data(:,1));
	J=N*g'*W*g;
	
	