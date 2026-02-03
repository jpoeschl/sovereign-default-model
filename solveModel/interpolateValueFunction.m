function VF = interpolateValueFunction(p,nextStates,VF_Int)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Future Endogenous States (i.e. Choices)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
kNew    = nextStates(:,1);
bNew    = nextStates(:,2);
mNew    = nextStates(:,3);
a_P_new = nextStates(:,4);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Adjust for the permanent shock
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

k_hat_New = kNew.*exp(-a_P_new);
b_hat_New = bNew.*exp(-a_P_new);

nextStates_hat = [k_hat_New b_hat_New nextStates(:,3:end)];

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Future Derived States
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

l_hat_New = computeLiquidFunds(p,nextStates_hat);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Value Function
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

if ndims(VF_Int.Values) == 3

    VF = exp(a_P_new).*VF_Int(b_hat_New,mNew,l_hat_New);
    
else
    
    VF = exp(a_P_new).*(l_hat_New + VF_Int(b_hat_New,mNew));
    
end
    
