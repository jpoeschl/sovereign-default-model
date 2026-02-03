function [D,E] = computeDividend(p,States,Choices,Q_S,Q_L)
% computeDividend Computes Dividends

% States
B_old   = States(:,1);
Y_i     = States(:,2);
Y       = States(:,3);
MP      = States(:,4);

% Choices
B_new = Choices(:,1);

% debt issuance
J = B_new - (1-p.mu_L)*B_old;

% consumption
E = L_old  ...
    + Q_L.*(B_L_new - (1-p.mu_L).*B_L_old);


% equity issuance cost
isEquityIssuance = E < 1e-6;   
equityIssuanceCost = (p.phi_0 + p.phi_1.*abs(E) + p.phi_2*E.^2).*isEquityIssuance;

% equity payout tax
isEquityPayout = E > 1e-6;
equityPayoutTax = p.tau_E.*abs(E).*isEquityPayout;

% dividends
D = E - equityIssuanceCost - equityPayoutTax;
    