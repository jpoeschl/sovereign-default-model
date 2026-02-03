function TS = monteCarloSimulation(p, ...
    Functions,Shocks,nFirms, ...
    nQuarters,nBurnIn,Grid,IntGrid)

% draw a series of shocks for any firm
nQuarters = nBurnIn + nQuarters;

% preallocation
TS = struct;
TS.Y      = zeros(nQuarters,nFirms);
TS.Y_i      = zeros(nQuarters,nFirms);
TS.MP      = zeros(nQuarters,nFirms);
TS.b        = zeros(nQuarters,nFirms);
TS.b_hat_prime    = zeros(nQuarters,nFirms);
TS.default  = zeros(nQuarters,nFirms);
TS.V        = zeros(nQuarters,nFirms);
TS.Q_S      = zeros(nQuarters,nFirms);
TS.Q_L      = zeros(nQuarters,nFirms);
TS.C        = zeros(nQuarters,nFirms);
TS.output   = zeros(nQuarters,nFirms);
TS.EDF      = zeros(nQuarters,nFirms);
TS.isExcluded = zeros(nQuarters,nFirms);

% initial values
TS.b_hat_prime(1,:)   = zeros(1,nFirms);
TS.Y(1,:)       = Shocks.eps_Y(1,:);
TS.Y_i(1,:)     = p.mu_Y_i + sqrt(p.sigma_Y_i^2/(1-p.rho_Y_i^2))*Shocks.eps_Y_i(1,:);

for iQuarter = 2:nQuarters
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Exogenous Productivity States
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    TS.Y(iQuarter,:) =  Shocks.eps_Y(iQuarter,:);
    
    TS.Y_i(iQuarter,:) =  (1-p.rho_Y_i)*p.mu_Y_i + p.rho_Y_i*TS.Y_i(iQuarter-1,:) + p.sigma_Y_i*Shocks.eps_Y_i(iQuarter,:);
    
    % TS.Y_i(iQuarter,:) = Shocks.eps_Y_i(iQuarter,:);

    % adjust to lie on grid    
    TS.Y_i(iQuarter,TS.Y_i(iQuarter,:) <= min(IntGrid.Y_i)) = min(IntGrid.Y_i);
    TS.Y_i(iQuarter,TS.Y_i(iQuarter,:) >= max(IntGrid.Y_i)) = max(IntGrid.Y_i);
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Collect States
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        
%     TS.b(iQuarter,:) = TS.b_hat_prime(iQuarter-1,:)./exp(TS.Y_i(iQuarter,:) + TS.Y(iQuarter,:));
    TS.b(iQuarter,:) = TS.b_hat_prime(iQuarter-1,:); 
    
    States = [TS.b(iQuarter,:); ...
            TS.Y_i(iQuarter,:); 
            TS.Y(iQuarter,:); 
            TS.MP(iQuarter,:)]';
    
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Decisions, No Default, Young Firms
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    B_old = States(:,1);
    Y_i = States(:,2);
    Y = States(:,3);

    % k and leverage
    B_new =  ...
        Functions.young.debtChoice(States(:,Grid.Size.all > 1));
    
    % adjust to lie on grid    
    B_new(B_new <= min(IntGrid.B)) = min(IntGrid.B);
    B_new(B_new >= max(IntGrid.B)) = max(IntGrid.B);
    
    % collect
    Choices_NoDefault = B_new;
    
    nextStates = [Choices_NoDefault States(:,[2 3 4])];
    
    % bond prices and expectations
    vec_QL = ...
        Functions.young.Q([nextStates(:,IntGrid.Size.all > 1) p.mu_L*ones(nFirms,1)]);
    
    vec_QS = ...
        Functions.young.Q([nextStates(:,IntGrid.Size.all > 1) p.mu_S*ones(nFirms,1)]);
    
    vec_EV = Functions.young.EV(nextStates(:,IntGrid.Size.all > 1));
    
    vec_EDF = 400*Functions.young.EDF(nextStates(:,IntGrid.Size.all > 1));

    % collect
    Exp_NoDefault = [vec_EV vec_QL vec_QS];  

    % output
    output_NoDefault = exp(p.mu_Y_bar + Y_i + Y);

    % consumption
    consumption_NoDefault = output_NoDefault - (p.mu_L + p.z*(1-p.mu_L))*B_old + vec_QL.*(B_new - (1-p.mu_L)*B_old);
    
    % value function
    V_NoDefault = p.U(consumption_NoDefault) + vec_EV;
    
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Decisions, Default
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    
    % Choices
    debtChoiceDefault           = min(Grid.B)*ones(nFirms,1);
    
    Choices_Default = debtChoiceDefault;
    
    % Expectations
    vec_EX = Functions.young.EX(nextStates(:,IntGrid.Size.all > 1));
    vec_QS = zeros(nFirms,1);
    vec_QL = zeros(nFirms,1);
    
    Exp_Default = [vec_EX vec_QL vec_QS];

    % output
    output_Default = exp(p.mu_Y_bar + Y_i + Y) - p.phi(exp(p.mu_Y_bar + Y_i + Y));

    % consumption
    consumption_Default = output_Default;
        
    % value function
    V_Default = p.U(consumption_Default) + vec_EX;
        
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Determine whether firms default or not
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    % default decision
    isDefault = V_Default > V_NoDefault;
    
    TS.default(iQuarter,:) = isDefault';
    
    % exclusion
    stayExcluded = (TS.default(iQuarter-1,:) == 1 | TS.isExcluded(iQuarter-1,:) == 1) & Shocks.exclusion(iQuarter,:) > p.xi; 
    
    isExcluded = isDefault == 1 | stayExcluded' == 1;
    
    % credit market exclusion
    TS.isExcluded(iQuarter,:) = isExcluded; 
    
    % Choices
    TS.b_hat_prime(iQuarter,:) = (Choices_NoDefault(:,1).*(1-isExcluded) + ...
        Choices_Default(:,1).*isExcluded)';
    
    TS.output(iQuarter,:) = (output_NoDefault(:,1).*(1-isExcluded) + ...
            output_Default(:,1).*isExcluded)';

    TS.C(iQuarter,:) = (consumption_NoDefault(:,1).*(1-isExcluded) + ...
        consumption_Default(:,1).*isExcluded)';
    
    % Expectations
    TS.EV(iQuarter,:) = (Exp_NoDefault(:,1).*(1-isExcluded) + ...
        Exp_Default(:,1).*isExcluded)';
    TS.Q_S(iQuarter,:) = (Exp_NoDefault(:,3).*(1-isExcluded) + ...
        Exp_Default(:,3).*isExcluded)';
    TS.Q_L(iQuarter,:) = (Exp_NoDefault(:,2).*(1-isExcluded) + ...
        Exp_Default(:,2).*isExcluded)';
    TS.EDF(iQuarter,:) = (vec_EDF.*(1-isExcluded) + ...
        1.*isExcluded)'; 
    
    % value functions
    TS.V(iQuarter,:) = (V_NoDefault.*(1-isExcluded))' + ...
        (V_Default.*isExcluded)';
      
end

TS.yield  = (p.mu_L + (1-p.mu_L)*p.z)./TS.Q_L - p.mu_L;
TS.spread = (1 + TS.yield) - (1 + p.r_F);

TS.yield(TS.isExcluded == 1) = nan;
TS.spread(TS.isExcluded == 1) = nan;

TS.trade_balance = TS.output - TS.C;

% discard the burnin period
%--------------------------------------------------------------------------
field_names = fieldnames(TS);
n_fields = length(field_names);

for ii = 1:n_fields

    eval(sprintf('TS.%s = TS.%s(nBurnIn+1:end,:);',field_names{ii},field_names{ii}))

end

