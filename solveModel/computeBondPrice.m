function [EV,QL,QS,EDF,EX] = computeBondPrice(p,nextStates_eop, ...
    Funs, ...
    cdf_eta_Y_i_threshold_int,cdf_eta_Y_i_min,cdf_eta_Y_i_max, ...
    Grid,IntGrid)
% compute the bond prices on end of period state variables
% (b_prime,Y_i,Y,MP)
% taste shock variant

n_endo = size(nextStates_eop,1);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Number of exogenous states
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
n_eta_Y_i       = IntGrid.Size.eta_Y_i;
n_eta_Y         = IntGrid.Size.Y;
n_eta_MP        = IntGrid.Size.MP;
n_exo           = n_eta_Y_i*n_eta_Y*n_eta_MP;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% create the shock matrices in columns
% ordering:
% Y_i repeated first
% Y repeated second
% MP repeated last
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Construct the nodes and transition probabilities for country-specific
% persistent income
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

[quad_eta_Y_i,quad_prob_eta_Y_i] = qnwlege(n_eta_Y_i,-1,1);

quad_prob_eta_Y_i = repmat(quad_prob_eta_Y_i',Grid.Size.Y_i,1);

quad_eta_Y_i = kron(ones(n_eta_MP,1),kron(ones(n_eta_Y,1),quad_eta_Y_i));
prob_eta_Y_i = kron(ones(n_eta_MP),kron(ones(n_eta_Y),quad_prob_eta_Y_i'));

quad_eta_Y_i = repmat(quad_eta_Y_i',n_endo,1);
prob_eta_Y_i = kron(prob_eta_Y_i',ones(prod(IntGrid.Size.choice),1));

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Construct the nodes and transition probabilities for aggregate persistent
% income
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

Y_prime = kron(ones(n_eta_MP,1),kron(IntGrid.Y,ones(n_eta_Y_i,1)));
prob_Y = kron(ones(n_eta_MP),kron(IntGrid.trans_Y',ones(n_eta_Y_i,Grid.Size.Y_i)));

Y_prime = repmat(Y_prime',n_endo,1);
prob_Y = kron(prob_Y',ones(prod(IntGrid.Size.choice),1));

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Construct the nodes and transition probabilities for aggregate monetary
% policy
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

MP_prime = kron(kron(IntGrid.MP,ones(n_eta_Y,1)),ones(n_eta_Y_i,1));
prob_MP = kron(kron(IntGrid.trans_MP',ones(n_eta_Y)),ones(n_eta_Y_i,Grid.Size.Y_i));

MP_prime = repmat(MP_prime',n_endo,1);
prob_MP = kron(prob_MP',ones(prod(IntGrid.Size.choice),1));

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% end of period state variables in rows
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
b_prime     = repmat(nextStates_eop(:,1),1,n_exo);
Y_i_0       = repmat(nextStates_eop(:,2),1,n_exo);
Y_0         = repmat(nextStates_eop(:,3),1,n_exo);
MP_0        = repmat(nextStates_eop(:,4),1,n_exo);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% cdf of the nodes for the idiosyncratic shock
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% interpolate on the cdf associated with the level of epsilon that
% makes the firm indifferent between defaulting or not (found in
% computeDefaultThreshold)

nextStates = [b_prime(:) Y_i_0(:) Y_prime(:) MP_prime(:)];

% it would be faster to interpolate on the threshold on only b_L and M
cdf_eta_Y_i_threshold1 = cdf_eta_Y_i_threshold_int(nextStates(:,IntGrid.Size.all > 1));

cdf_eta_Y_i_threshold2 = reshape(cdf_eta_Y_i_threshold1,n_endo,n_exo);

cdf_eta_Y_i_threshold2 = bound(cdf_eta_Y_i_threshold2, ...
    cdf_eta_Y_i_min,cdf_eta_Y_i_max);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% space the cdf between cdf_epsilon_min and cdf_epsilon_threshold2
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
cdfVal = 0.5*(1 + quad_eta_Y_i).*(cdf_eta_Y_i_threshold2 - cdf_eta_Y_i_min) + cdf_eta_Y_i_min;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% nodes for the idiosyncratic capital quality shock
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
eta_Y_i = norminv(cdfVal);

eta_Y_i_Default = eta_Y_i;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% beginning of period state variables in the next period
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

Y_i_prime = (1-p.rho_Y_i)*p.mu_Y_i + p.rho_Y_i*Y_i_0 + p.sigma_Y_i*eta_Y_i;

nextStates_bop = [b_prime(:) vec(Y_i_prime) vec(Y_prime) vec(MP_prime)];

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Compute the function in default
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% delta_V = V_noDefault - V_Default - eps
% default delta_V + eps <= 0 <=> eps <= - delta_V
% default probability: F(eps) = F(-delta_V) where F(.) is the cdf of eps

% delta_V = Funs.delta_V(nextStates_bop(:,Grid.Size.all > 1));

% def_prob = reshape(normcdf(-delta_V,0,p.sigma_eps),n_endo,n_exo);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% transition matrix
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

probAll_Default = prob_Y.*prob_MP.*(0.5.*prob_eta_Y_i.*(cdf_eta_Y_i_threshold2 - cdf_eta_Y_i_min));

% probAll_Default = prob_Y.*prob_eta_Y_i.*prob_MP.*def_prob;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% evaluate function in default
% bond: nothing
% sovereign: default value function
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% reshape
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

repaymentDefault_QS = 0;

repaymentDefault_QL = 0;

repaymentDefault_EV = Funs.V_Default(nextStates_bop(:,Grid.Size.all > 1));

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% reshape 
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

repaymentDefault_EV = reshape(repaymentDefault_EV,n_endo,n_exo);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% cdf of the nodes for the idiosyncratic shock - no default states
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% find the points over which to integrate (the weights remain
% unchanged!)
% the points are spaced between cdf_epsilon_threshold2 and cdf_epsilon_max
cdfVal = 0.5*(1 + quad_eta_Y_i).*(cdf_eta_Y_i_max - cdf_eta_Y_i_threshold2) + cdf_eta_Y_i_threshold2;  

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% nodes for the idiosyncratic capital quality shock
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
eta_Y_i = norminv(cdfVal);

eta_Y_i_NoDefault = eta_Y_i;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% beginning of period state variables in the next period
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

Y_i_prime = (1-p.rho_Y_i)*p.mu_Y_i + p.rho_Y_i*Y_i_0 + p.sigma_Y_i*eta_Y_i;

nextStates_bop = [b_prime(:) vec(Y_i_prime) vec(Y_prime) vec(MP_prime)];

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% transition matrix, no default
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% probAll_NoDefault = prob_Y.*prob_eta_Y_i.*prob_MP.*(1-def_prob);

probAll_NoDefault = prob_Y.*prob_MP.*(0.5.*prob_eta_Y_i.*(cdf_eta_Y_i_max - cdf_eta_Y_i_threshold2));

% E_eta_Y_i = mean(sum(probAll_NoDefault.*eta_Y_i_NoDefault + probAll_Default.*eta_Y_i_Default,2));
% 
% SD_eta_Y_i = mean(sum(probAll_NoDefault.*(eta_Y_i_NoDefault - E_eta_Y_i).^2 + probAll_Default.*(eta_Y_i_Default - E_eta_Y_i).^2,2).^0.5);
% 
% SKEW_eta_Y_i = mean(sum(probAll_NoDefault.*(eta_Y_i_NoDefault - E_eta_Y_i).^3 + probAll_Default.*(eta_Y_i_Default - E_eta_Y_i).^3,2));
% 
% fprintf('First three moments of the approximated distribution: Mean: %6.2f SD: %6.2f Skewness: %6.2f \n',E_eta_Y_i,SD_eta_Y_i,SKEW_eta_Y_i)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% evaluate function 
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%  

vec_q_S = Funs.q_S(nextStates_bop(:,Grid.Size.all > 1));
vec_q_L = Funs.q_L(nextStates_bop(:,Grid.Size.all > 1));

% bound below by zero
vec_q_S = max(vec_q_S,0);
vec_q_L = max(vec_q_L,0);

% bound above by the risk-free bond price
vec_q_S(vec_q_S >= p.QS_RF) = p.QS_RF;
vec_q_L(vec_q_L >= p.QL_RF) = p.QL_RF;

repaymentNoDefault_EV = Funs.V_NoDefault(nextStates_bop(:,Grid.Size.all > 1));

repaymentNoDefault_QS = vec_q_S;

repaymentNoDefault_QL = vec_q_L;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% reshape 
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
repaymentNoDefault_EV = reshape(repaymentNoDefault_EV,n_endo,n_exo);

repaymentNoDefault_QS = reshape(repaymentNoDefault_QS,n_endo,n_exo);

repaymentNoDefault_QL = reshape(repaymentNoDefault_QL,n_endo,n_exo);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% integrate function in default
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
QS_Default1 = probAll_Default.*repaymentDefault_QS;

QL_Default1 = probAll_Default.*repaymentDefault_QL;

EV_Default1 = probAll_Default.*repaymentDefault_EV;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% evaluate function outside default 
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
QS_NoDefault1 = probAll_NoDefault.*repaymentNoDefault_QS;

QL_NoDefault1 = probAll_NoDefault.*repaymentNoDefault_QL;

EV_NoDefault1 = probAll_NoDefault.*repaymentNoDefault_EV;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% sum up over default states
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
QS_Default = sum(QS_Default1,2);

QL_Default = sum(QL_Default1,2);

EV_Default = sum(EV_Default1,2);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% sum up over no default states
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
EV_NoDefault = sum(EV_NoDefault1,2);

QS_NoDefault = sum(QS_NoDefault1,2);

QL_NoDefault = sum(QL_NoDefault1,2);

EDF = sum(probAll_Default,2);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% sum up over default and no default states
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

EV = p.beta*(EV_NoDefault + EV_Default)/(cdf_eta_Y_i_max - cdf_eta_Y_i_min);

QS = 1/(1+p.r_F)*(QS_NoDefault + QS_Default)/(cdf_eta_Y_i_max - cdf_eta_Y_i_min);

QL = 1/(1+p.r_F)*(QL_NoDefault + QL_Default)/(cdf_eta_Y_i_max - cdf_eta_Y_i_min);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% compute the expected value function in states where the sovereign is
% excluded from the bond market
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

cdfVal = 0.5*(1 + quad_eta_Y_i).*(cdf_eta_Y_i_max - cdf_eta_Y_i_min) + cdf_eta_Y_i_min;

eta_Y_i = norminv(cdfVal);

Y_i_prime = (1-p.rho_Y_i)*p.mu_Y_i + p.rho_Y_i*Y_i_0 + p.sigma_Y_i*eta_Y_i;

nextStates_bop = [zeros(size(b_prime(:))) vec(Y_i_prime) vec(Y_prime) vec(MP_prime)];

repaymentDefault_EV = Funs.V_Default(nextStates_bop(:,Grid.Size.all > 1));

repaymentNoDefault_EV = Funs.V_NoDefault(nextStates_bop(:,Grid.Size.all > 1));

repaymentDefault_EV = reshape(repaymentDefault_EV,n_endo,n_exo);

repaymentNoDefault_EV = reshape(repaymentNoDefault_EV,n_endo,n_exo);

probAll = prob_Y.*prob_MP.*(0.5.*prob_eta_Y_i.*(cdf_eta_Y_i_max - cdf_eta_Y_i_min));

EX = p.beta*sum(probAll.*(p.xi*repaymentNoDefault_EV + (1-p.xi)*repaymentDefault_EV),2)/(cdf_eta_Y_i_max - cdf_eta_Y_i_min);