function p = setParams(modelVersion)

p = struct;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Baseline Calibration
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%--------------------------------------------------------------------------
% household preferences
%--------------------------------------------------------------------------
p.beta      = 0.95402;   % discount factor
p.gamma     = 2;         % risk aversion
p.U         = @(C) max(C,1e-3).^(1-p.gamma)./(1-p.gamma);

%--------------------------------------------------------------------------
% default
%--------------------------------------------------------------------------
p.xi        = 0.0385;   % probability of reentry
p.d_0       = -0.18819; % default cost parameter
p.d_1       = 0.24558;
p.phi       = @(Y) max(0,p.d_0*Y + p.d_1*Y.^2);

%--------------------------------------------------------------------------
% aggregate income process
%--------------------------------------------------------------------------
p.rho_Y     = 0.95;  % persistence
p.sigma_Y   = 0.007; % volatility
p.lambda_Y  = 4;      % range if using tauchen
p.mu_Y      = -(p.sigma_Y^2/(1-p.rho_Y^2))/2; % mean
% p.mu_A_P      = 0; % mean

%--------------------------------------------------------------------------
% idiosyncratic persistent income process
%--------------------------------------------------------------------------
p.rho_Y_i       = 0.948503; % persistence
p.sigma_Y_i     = 0.027092; % idiosyncratic volatility
p.lambda_Y_i    = 4; % range if using tauchen
p.mu_Y_i        = -(p.sigma_Y_i^2/(1-p.rho_Y_i^2))/2; % mean
% p.mu_A_T      = 0; % mean

%--------------------------------------------------------------------------
% idiosyncratic iid income shock
%--------------------------------------------------------------------------
p.sigma_eps = 1e-3;
p.mu_eps = 0;

%--------------------------------------------------------------------------
% debt financing
%--------------------------------------------------------------------------
p.mu_L      = 0.999; % 5 year bond
p.mu_L_bar  = 0.05;
p.mu_S      = 1; % 1 qtr bond

p.r_F       = 0.01; % risk-free rate
p.z         = 0.03; % coupon

p.QS_RF     = 1;
p.QL_RF     = (p.mu_L + p.z)/(1 - (1-p.mu_L)/(1 + p.r_F)) - p.z;

%--------------------------------------------------------------------------
% restrict the maturities the firm can use
%--------------------------------------------------------------------------
p.onlyShortTerm = 0;
p.onlyLongTerm = 0;

p.mu_Y_bar = log(10);

if strcmp(modelVersion,'Arellano') == 1
    
    p.mu_L      = 0.9999;
    p.mu_L_bar  = p.mu_L;

    p.z = 0;
    
    p.QL_RF     = (p.mu_L + p.z)/(1 - (1-p.mu_L)/(1 + p.r_F)) - p.z;
    
    p.beta = 0.953;
    p.gamma = 2;
    p.U         = @(C) max(C,1e-9).^(1-p.gamma)./(1-p.gamma);
    p.dUdC      = @(C) max(C,1e-9).^(-p.gamma);
    p.dUdC_inv  = @(U) U.^(-1/p.gamma);
    
    p.xi = 0.282;
    p.r_F = 0.017;
    
    p.rho_Y_i       = 0.945; % persistence
    p.sigma_Y_i     = 0.025; % idiosyncratic volatility
    p.lambda_Y_i    = 1.3089; % range if using tauchen (1.3089 for the Hatchondo et al. results, 2.5 for the Jang & Lee results)
    p.mu_Y_i        = 0; % mean   
    
    p.phi         = @(Y) Y - min(Y,0.969*(exp(p.mu_Y_bar + p.mu_Y_i + 1/2*p.sigma_Y_i^2/(1-p.rho_Y_i^2))));
    
end