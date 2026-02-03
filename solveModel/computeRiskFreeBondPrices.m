function [QS_RF,QL_RF] = computeRiskFreeBondPrices(p,Grid)

% step 1: create current and future productivity
A_P = repmat(Grid.A_P,1,Grid.Size.A_P);
A_P_prime = repmat(Grid.A_P',Grid.Size.A_P,1);

% step 2: compute the sdf
sigma_eta = p.gamma_0 + p.gamma_1*(A_P - p.mu_A_P);
sdf1 = p.beta*exp(sigma_eta.*((1-p.rho_A_P)*p.mu_A_P + p.rho_A_P*A_P - A_P_prime) - sigma_eta.^2/2*p.sigma_A_P^2);

% adjust such that the expectation of the SDF is always exactly equal to
% the discount rate
E_sdf = sum(Grid.trans_A_P.*sdf1,2);
sdf = sdf1 + p.beta - repmat(E_sdf,1,Grid.Size.A_P);

sdf_adj = 1./(1 + ((1-sdf)./sdf)*(1-p.tau_I));

% step 3: compute the risk-adjusted probabilities
trans_A_P_adj = sdf_adj.*Grid.trans_A_P;

% step 4: compute the short-term bond price
QS_RF = trans_A_P_adj*ones(Grid.Size.A_P,1)*(1+p.c_S);

% step 5: compute the long-term bond price
QL_RF = (eye(Grid.Size.A_P) - (1-p.mu_L)*trans_A_P_adj)\(trans_A_P_adj*ones(Grid.Size.A_P,1))*(p.mu_L+p.c_S);