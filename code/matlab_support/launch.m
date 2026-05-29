%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%% Chris Walters %%%%%%%%%%%%%%%%%%%%%%
%%% Dec 2023 %%%%%%%%%%%%%%%%%%%%%%%%%%
%%% This program launches the hierarchical
%%%% log spline estimator
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%% SET UP MATLAB %%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    
         %%%Basic setup;
         clear all;
	    rng(1234);

        %Choose characteristic to study;
        characteristic='race';

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%% IMPORT DATA %%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

	data=csvread(['ests_matlab' characteristic '.csv']);
	d=data(:,1);
	theta_hat=data(:,2);
	s=data(:,3);