function [valueFunction,vecC,vec_EV,vec_QS,vec_QL] = computeValueFunction(p,States,Choices,Funs,Grid,IntGrid,isRescaled)

B_old       = States(:,1);
Y_i         = States(:,2);
Y           = States(:,3);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Choices
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

if isRescaled == 1 && length(Y_i) == 1
        
    lB = min(IntGrid.B);
    uB = max(IntGrid.B);
    
    Choices = lB + (uB - lB).*Choices;
 
end

B_new = Choices(:,1);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Expected Value Function
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

vec_EV = Funs.EV(Choices(:,IntGrid.Size.choice > 1));

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Bond Price, New Debt
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

if p.onlyLongTerm == 1
    vec_QS = 1;
else   
    vec_QS = Funs.QS(Choices(:,IntGrid.Size.choice > 1));
end
% make sure that the bond price is not less than zero and not more than the
% risk-free bond price

% note that this adjustment can be problematic in the case of the last
% period problem - figure out a way to account for that!

if length(Y_i) == 1
    vec_QS = max(vec_QS,0);
    vec_QS = min(vec_QS,p.QS_RF/(1+p.r_F));
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Bond Price, New Debt
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

if p.onlyShortTerm == 1
    vec_QL = 1;
else
    vec_QL = Funs.QL(Choices(:,IntGrid.Size.choice > 1));
end

% make sure that the bond price is not less than zero and not more than the
% risk-free bond price
if length(Y_i) == 1
    vec_QL = max(vec_QL,0);
    vec_QL = min(vec_QL,p.QL_RF/(1+p.r_F));
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% consumption
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

vecC = exp(p.mu_Y_bar + Y_i + Y) - (p.mu_L + p.z*(1-p.mu_L))*B_old + vec_QL.*(B_new - (1-p.mu_L)*B_old);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% value function
% the constraint enters via a penalty function
% plus, the firm has a tiny preference for M'=1 to ensure that the debt
% maturity structure is determinate in zero leverage states
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

valueFunction = p.U(vecC) + vec_EV;


