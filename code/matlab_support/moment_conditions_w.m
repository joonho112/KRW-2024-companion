function [g V] = moment_conditions_w(delta,data,get_cov,group_fx,characteristic,W);

	[g V] = moment_conditions(delta,data,0,group_fx,characteristic);

	g = W*g;
	