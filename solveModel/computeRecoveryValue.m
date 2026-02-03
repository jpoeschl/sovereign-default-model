function recoveryValue = computeRecoveryValue(p,States,Grid)
%computeLiquidFunds Net Worth of the Firm

% query states
K_old       = States(:,1);      % capital stock
B_old       = States(:,2);      % debt
A_P_old     = States(:,4);      % aggregate productivity
A_T_old 	= States(:,5);      % idiosyncratic productivity
eps_old     = States(:,6);      % idiosyncratic capital quality

% composite productivity states
A_old = exp(A_P_old + A_T_old);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% state-dependent recovery rates
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

nStates = length(A_P_old);

A_P_old1 = repmat(A_P_old,1,Grid.Size.A_P);

A_P_grid1 = repmat(Grid.A_P',nStates,1);

A_P_pos = A_P_old1 == A_P_grid1;

chi_vals1 = repmat(p.chi_vals,nStates,1);

chi_vals = chi_vals1(A_P_pos);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Recovery Value
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

Pi_Default = A_old.*K_old.^p.alpha - ...
    (p.psi_1 + p.delta)*(1 + eps_old).*K_old - p.psi_0;

Tax_Default = p.tau*Pi_Default;

L_old = (Pi_Default - Tax_Default + (1 + eps_old).*K_old);

recoveryValue = bound(chi_vals.*L_old./B_old - p.chi_0 - p.chi_2*(L_old./B_old).^2,0,1);

end
