function [lowerBound_K,upperBound_K,upperBound_B,K_opt] = computeSteadyState(p,opt,Grid)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% productivity today in columns
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
[A_P_1,A_T_1] = ndgrid(Grid.A_P,Grid.A_T);

A_P = repmat(A_P_1(:),1,Grid.Size.exo);
A_T = repmat(A_T_1(:),1,Grid.Size.exo);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% productivity tomorrow in rows
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
A_P_prime = repmat(A_P_1(:)',Grid.Size.exo,1);
A_T_prime = repmat(A_T_1(:)',Grid.Size.exo,1);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% compute the sdf
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% time-varying risk aversion
sigma_eta = p.gamma_0 + p.gamma_1*(A_P - p.mu_A_P);

% sdf
sdf1 = exp(log(p.beta) + sigma_eta.*(p.rho_A_P*A_P + (1-p.rho_A_P)*p.mu_A_P - A_P_prime) - sigma_eta.^2/2*p.sigma_A_P^2);

% adjust such that the expectation of the SDF is always exactly equal to
% the discount rate
E_sdf = sum(Grid.trans_exo.*sdf1,2);
sdf = sdf1 + p.beta - repmat(E_sdf,1,Grid.Size.exo);

% adjust for personal income tax
sdf_adj = 1./(1 + ((1-sdf)./sdf)*(1-p.tau_I));

E_sdf = sum(Grid.trans_exo.*sdf_adj,2);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% analytical capital stock choice in a model without any real or financial frictions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% from the capital FOC for a firm that is never constrained
K_opt =  ((p.alpha*(1-p.tau)*sum(Grid.trans_exo.*sdf_adj.*exp(A_P_prime + A_T_prime),2)) ...
    ./(1-sum(Grid.trans_exo.*sdf_adj,2)*(1 - p.delta*(1-p.tau)))).^(1/(1-p.alpha));

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% compute the upper and the lower bound of the state space
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
lowerBound_K = opt.lowerBounds(1)*min(K_opt);

upperBound_K = opt.upperBounds(1)*max(K_opt);

upperBound_B = opt.upperBounds(2)*max(K_opt);