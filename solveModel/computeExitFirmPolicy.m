function [PolicyFunctions_exit,ValueFunctions_exit, ...
    ValueFunctions_last] = computeExitFirmPolicy(p,Grid,IntGrid)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Grid on B,Y_i,Y,MP for the value and policy functions outside default
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
[nd_B,nd_Y_i,nd_Z,nd_MP] = ndgrid(Grid.B,Grid.Y_i,Grid.Y,Grid.MP);

vecStates = [vec(nd_B) vec(nd_Y_i) vec(nd_Z) vec(nd_MP)];

nStates = size(vecStates,1);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Grid on B,Y_i,Y,MP for the value and policy functions in default
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
[nd_Y_i,nd_Z,nd_MP] = ndgrid(Grid.Y_i,Grid.Y,Grid.MP);

vecStates_Default = [vec(nd_Y_i) vec(nd_Z) vec(nd_MP)];

nStates_Default = size(vecStates_Default,1);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Grid on B,Y_i,Y,MP for the expected value and bond price functions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
[nd_B,nd_Y_i,nd_Z,nd_MP] = ndgrid(IntGrid.B,IntGrid.Y_i,IntGrid.Y,IntGrid.MP);

vecNextStates = [vec(nd_B) vec(nd_Y_i) vec(nd_Z) vec(nd_MP)];

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Choice Grid on B'
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

ChoiceGrid = IntGrid.B;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Terminal Period (T)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% States
B_old           = vecStates(:,1);
Y_i_old         = vecStates(:,2);
Y_old           = vecStates(:,3);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Value Function (T)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

consumption_NoDefault = exp(p.mu_Y_bar + Y_i_old + Y_old) - B_old;
consumption_Default = exp(p.mu_Y_bar + Y_i_old + Y_old) - p.phi(exp(p.mu_Y_bar + Y_i_old + Y_old));

Vals.V_NoDefault = p.U(consumption_NoDefault);

Vals.V_Default = p.U(consumption_Default);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Bond Repayment (T)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
Vals.q_NoDefault = ones(nStates,Grid.Size.Mat);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Interpolate the value function and bond price functions on the
% expectations grid
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

Funs = struct;

mat_V_NoDefault = reshape(Vals.V_NoDefault,Grid.Size.all);
mat_V_Default = reshape(Vals.V_Default,Grid.Size.all);

mat_q_L = reshape(Vals.q_NoDefault(:,1),Grid.Size.all);
mat_q_S = reshape(Vals.q_NoDefault(:,2),Grid.Size.all);

Funs.V_NoDefault = griddedInterpolant(Grid.cell(Grid.Size.all > 1),squeeze(mat_V_NoDefault),'makima','nearest');
Funs.V_Default = griddedInterpolant(Grid.cell(Grid.Size.all > 1),squeeze(mat_V_Default),'makima','nearest');
Funs.delta_V = griddedInterpolant(Grid.cell(Grid.Size.all > 1),squeeze(mat_V_NoDefault - mat_V_Default),'makima','nearest');

Funs.q_L = griddedInterpolant(Grid.cell(Grid.Size.all > 1),squeeze(mat_q_L),'makima','nearest');
Funs.q_S = griddedInterpolant(Grid.cell(Grid.Size.all > 1),squeeze(mat_q_S),'makima','nearest');
    
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Optimal Choices (T-1)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Compute the expected value function and the expected bond prices on
% (B',Y_i,Y,MP)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Compute the future default threshold on (B,M,A_P)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

tic
[cdf_eps_threshold_int,cdf_eps_min,cdf_eps_max] = computeDefaultThreshold(p,vecNextStates,Funs.delta_V,Grid,IntGrid);
time_threshold = toc;
fprintf('Period T default threshold computation done, took %6.2f seconds \n',time_threshold)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Compute the bond prices and the expected value function
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

tic
[vec_EV,~,vec_Q(:,2),vec_EDF,vec_EX] = computeBondPrice(p,vecNextStates,Funs, ...
    cdf_eps_threshold_int,cdf_eps_min,cdf_eps_max, ...
    Grid,IntGrid);
time_expectations = toc;
fprintf('Period T expectations computation done, took %6.2f seconds \n',time_expectations)

% note that the long-term bond price in the case of exit is equal to the
% short-term bond price, as both effectively become one period bonds

vec_Q(:,1) = vec_Q(:,2);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% store
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

ValueFunctions_last.Q = vec_Q;
ValueFunctions_last.EV = vec_EV;
ValueFunctions_last.EDF = vec_EDF;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Interpolate
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

matEV = reshape(vec_EV,IntGrid.Size.all);
matEX = reshape(vec_EX,IntGrid.Size.all);
matQ = reshape(vec_Q,[IntGrid.Size.all,IntGrid.Size.Mat]);

for ii = 1:Grid.Size.Y_i
    for jj = 1:Grid.Size.Y
        for kk = 1:Grid.Size.MP

            Funs(ii,jj,kk).EV = griddedInterpolant(IntGrid.cell_choice(IntGrid.Size.choice > 1),squeeze(matEV(:,ii,jj,kk)),'makima');
            Funs(ii,jj,kk).QL = griddedInterpolant(IntGrid.cell_choice(IntGrid.Size.choice > 1),squeeze(matQ(:,ii,jj,kk,1)),'makima');
            Funs(ii,jj,kk).QS = griddedInterpolant(IntGrid.cell_choice(IntGrid.Size.choice > 1),squeeze(matQ(:,ii,jj,kk,2)),'makima');
            Funs(ii,jj,kk).EX = griddedInterpolant(IntGrid.cell_choice(IntGrid.Size.choice > 1),squeeze(matEX(:,ii,jj,kk)),'makima');

        end
    end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% calculate the revenue from bond issuance Q(B' - (1-mu)B)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

vec_QB = vec_Q(:,1).*vecNextStates(:,1);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% calculate the derivative of the bond price w.r.t. B
% don't use interpolation here, as that will mess up the algorithm
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

nd_Q = squeeze(matQ(:,:,:,:,1));
nd_dQ_dB = zeros(size(matEV));

% forward differences for the first grid point
nd_dQ_dB(1,:) = (nd_Q(2,:) - nd_Q(1,:))./(nd_B(2,:) - nd_B(1,:));

% backward differences for the last grid point
nd_dQ_dB(end,:) = (nd_Q(end,:) - nd_Q(end-1,:))./(nd_B(end,:) - nd_B(end-1,:));

% central differences for interior grid points
nd_dQ_dB(2:end-1,:) = (nd_Q(3:end,:) - nd_Q(1:end-2,:))./(nd_B(3:end,:) - nd_B(1:end-2,:));

vec_dQdB = nd_dQ_dB(:);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Step 1: identify the risky borrowing limit
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

vec_dQB_dB = vec_dQdB.*vecNextStates(:,1) + vec_Q(:,1);

nd_dQB_dB = reshape(vec_dQB_dB,IntGrid.Size.all);
nd_QB = reshape(vec_QB,IntGrid.Size.all);

B_bar = zeros(IntGrid.Size.Y_i,1);
Q_bar = zeros(IntGrid.Size.Y_i,1);

for yy = 1:Grid.Size.Y_i
    
    for bb = 1:IntGrid.Size.B
        minVal = min(nd_dQB_dB(1:bb,yy));

        if minVal <= 0
            B_bar(yy) = bb;
            Q_bar(yy) = nd_QB(bb,yy);
            break
        end

        if bb == IntGrid.Size.B
            B_bar(yy) = bb;
            Q_bar(yy) = nd_QB(bb,yy);
        end
    end

end

% mesh(reshape(vec_dQB_dB,Grid.Size.B,Grid.Size.Y_i))
% 
% mesh(reshape(vec_QB,Grid.Size.B,Grid.Size.Y_i))
% hl = line(1:Grid.Size.Y_i,B_bar,Q_bar);
% 
% hl.Color = 'r';
% hl.LineWidth = 2;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% calculate the derivative of the expected value function w.r.t. B
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

nd_EV = squeeze(matEV(:,:,:,:,1));
nd_dEV_dB = zeros(size(nd_EV));

% forward differences for the first grid point
nd_dEV_dB(1,:) = (nd_EV(2,:) - nd_EV(1,:))./(nd_B(2,:) - nd_B(1,:));

% backward differences for the last grid point
nd_dEV_dB(end,:) = (nd_EV(end,:) - nd_EV(end-1,:))./(nd_B(end,:) - nd_B(end-1,:));

% central differences for interior grid points
nd_dEV_dB(2:end-1,:) = (nd_EV(3:end,:) - nd_EV(1:end-2,:))./(nd_B(3:end,:) - nd_B(1:end-2,:));

vec_dEV_dB = nd_dEV_dB(:);

vec_dEV_dB_dQB_dB = vec_dEV_dB./vec_dQB_dB;

nd_dEV_dB_dQB_dB = reshape(vec_dEV_dB_dQB_dB,IntGrid.Size.all);

% mesh(reshape(nd_dEV_dB_dQ_dB,IntGrid.Size.B,IntGrid.Size.Y_i))
% hl = line(1:Grid.Size.Y_i,B_bar,zeros(size(Q_bar)));
% 
% hl.Color = 'r';
% hl.LineWidth = 2;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Step 2: identify the concave and non-concave regions
% concave region: forall b_j < b_i EV(b_j) > EV(b_i) and forall b_j > b_i
% EV(b_j) < EV(b_i), i.e., the function is monotonically declining
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

lb_nonconcave_set = ones(Grid.Size.Y_i,1);
ub_nonconcave_set = B_bar;

for yy = 1:IntGrid.Size.Y_i
    % Calculate the difference between consecutive elements in `nd_dEV_dB_dQ_dB`
    % for the range 1 to B_bar(yy) - 1.
    is_not_concave = diff(nd_dEV_dB_dQB_dB(1:B_bar(yy), yy)) > 0;

    if any(is_not_concave) % then, a non-concave region exists
        % Get eligible values in non-concave regions for min and max
        eligible_values = nd_dEV_dB_dQB_dB(1:B_bar(yy), yy);
        nonconcave_values_upper = eligible_values([false; is_not_concave]); % Apply mask
        nonconcave_values_lower = eligible_values([is_not_concave; false]); % Apply mask

        % Find min and max of the non-concave region in a single pass
        min_nonconcave_set = min(nonconcave_values_lower);
        max_nonconcave_set = max(nonconcave_values_upper);

        % Determine the upper bound of the non-concave region
        if min_nonconcave_set <= nd_dEV_dB_dQB_dB(B_bar(yy), yy)
            ub_nonconcave_set(yy) = B_bar(yy);
        else
            % Find first occurrence of `min_nonconcave_set`
            ub_nonconcave_set(yy) = min(find(eligible_values - min_nonconcave_set > 0, 1,'last')+1,B_bar(yy));           
        end

        % Determine the lower bound of the non-concave region
        if max_nonconcave_set >= nd_dEV_dB_dQB_dB(1, yy)
            lb_nonconcave_set(yy) = 1;
        else
            % Find first occurrence of `max_nonconcave_set`
            lb_nonconcave_set(yy) = max(find(eligible_values - max_nonconcave_set < 0, 1)-1,1);
        end
    end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Step 3 & 4: invert the FOC on the endogenous asset grid 
% do this only for grid points below the risky borrowing limit
% compute implied consumption, cash on hand and bond holdings
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

nd_C_endogrid =  real(p.dUdC_inv(-nd_dEV_dB_dQB_dB));

nd_B_pos = repmat((1:Grid.Size.B)',1,Grid.Size.Y_i);
nd_B_bar = repmat(B_bar',Grid.Size.B,1);

nd_C_endogrid(nd_B_pos > nd_B_bar) = nan;

% surf(nd_C_endogrid)

nd_COH_endogrid = nd_C_endogrid - nd_QB;

nd_B_endogrid = exp(p.mu_Y_bar + reshape(vecNextStates(:,2),IntGrid.Size.all)) - nd_COH_endogrid;

nd_V_endogrid = p.U(nd_C_endogrid) + matEV;

nd_V_endogrid(isnan(nd_C_endogrid)) = nan;
nd_V_endogrid(nd_C_endogrid < 1e-9) = nan;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Step 5: find the global solutions in the non-concave set
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

global_ind = zeros(Grid.Size.B,Grid.Size.Y_i);

for yy = 1:Grid.Size.Y_i
    for bb = 1:B_bar(yy)  

        if bb < lb_nonconcave_set(yy) || bb > ub_nonconcave_set(yy)
            % if the grid point is in a concave region, it is the global
            % solution

            global_ind(bb,yy) = 1;

        else
            % if the grid point is in a non-concave region, check if the
            % point is a global solution given the cash on hand. if not,
            % discard the solution

            nonconcave_set = lb_nonconcave_set(yy):ub_nonconcave_set(yy);
            
            C_global = nd_COH_endogrid(bb,yy) + nd_QB(nonconcave_set,yy);
            V_global = p.U(C_global) + matEV(nonconcave_set,yy);

            [~,maxPos] = max(V_global);
            
            if nonconcave_set(maxPos) == bb
                global_ind(bb,yy) = 1;
            end
        end
    end
end

% scatter(nd_B_endogrid(global_ind(:,1) == 1,1),IntGrid.B(global_ind(:,1) == 1))

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% step 7: evaluate the policy function on the exogenous grid for current assets
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

nd_B_new_noDefault = zeros(Grid.Size.all);

for yy = 1:Grid.Size.Y_i
    
    % int_B_prime = griddedInterpolant(nd_B_endogrid(global_ind(:,yy)==1,yy),IntGrid.B(global_ind(:,yy) == 1));
    % 
    % nd_B_new_noDefault(:,yy) = int_B_prime(Grid.B);
    % 
    % nd_B_new_noDefault(nd_B_new_noDefault(:,yy) >= IntGrid.B(B_bar(yy)),yy) = IntGrid.B(B_bar(yy));

    [endogrid_sorted,sort_idx] = sort(nd_B_endogrid(global_ind(:,yy)==1,yy));
    exogrid = IntGrid.B(global_ind(:,yy) == 1);
    exogrid = exogrid(sort_idx);

    if length(exogrid) >= 2

        int_B_prime = griddedInterpolant(endogrid_sorted(~isnan(endogrid_sorted)),exogrid(~isnan(endogrid_sorted)));

        nd_B_new_noDefault(:,yy) = int_B_prime(Grid.B);

        nd_B_new_noDefault(nd_B_new_noDefault(:,yy) >= IntGrid.B(B_bar(yy)),yy) = IntGrid.B(B_bar(yy));

    end

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% preallocate for the computation of the value function
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

vec_B_new_noDefault = nd_B_new_noDefault(:);
vec_V_new_noDefault = zeros(nStates,1);
vec_C_new_noDefault = zeros(nStates,1);
vec_QS_new_noDefault = zeros(nStates,1);
vec_QL_new_noDefault = zeros(nStates,1);

vec_V_new_Default = zeros(nStates_Default,1);
vec_C_new_Default = zeros(nStates_Default,1);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Compute the policy functions, value function and continuation bond prices
% on (B,Y_i,Y,MP) in the case of no default
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% options = optimset('Display','off');
% 
% offset = 0.01;

tic
for ii = 1:nStates
    
    Y_i_pos     = find(Grid.Y_i == vecStates(ii,2));
    Y_pos       = find(Grid.Y == vecStates(ii,3));
    MP_pos      = find(Grid.MP == vecStates(ii,4));
    
    % isRescaled = 1;
    % 
    % handle = @(x) -computeValueFunction(p,vecStates(ii,:),x,Funs(Y_i_pos,Y_pos,MP_pos),Grid,IntGrid,isRescaled);
    % 
    % lB = min(IntGrid.B);
    % uB = max(IntGrid.B);
    % 
    % %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % % find a good starting point on a grid
    % %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % 
    % % rescale the choice grid to be between 0 and 1               
    % nChoices = size(ChoiceGrid,1);
    % 
    % lB_grid = repmat(lB,nChoices,1);
    % uB_grid = repmat(uB,nChoices,1);
    % 
    % ChoiceGrid_resc = (ChoiceGrid - lB_grid)./(uB_grid - lB_grid);
    % 
    % [V_grid] = handle(ChoiceGrid_resc);
    % 
    % [~,minPos_grid] = min(V_grid);
    % 
    % guess_grid = ChoiceGrid(minPos_grid,:);
    % 
    % %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % %  Compute a solution using the solver with the starting point from the
    % %  grid
    % %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%   
    % 
    % % if the guess is at or close to the boundary, move it into the interior            
    % guess_grid(guess_grid <= (1 + offset)*lB) = (1 + offset)*lB(guess_grid <= (1 + offset)*lB);
    % guess_grid(guess_grid >= (1 - offset)*uB) = (1 - offset)*uB(guess_grid >= (1 - offset)*uB);
    % 
    % % Scale the guess and the bounds to be between 0 and 1
    % guess_grid_resc = (guess_grid - lB)./(uB - lB);
    % 
    % uB_resc = ones(size(guess_grid_resc));
    % 
    % lB_resc = zeros(size(guess_grid_resc));
    % 
    % x1_resc = fminsearchbnd(handle,guess_grid_resc,lB_resc,uB_resc,options);
    % 
    % % rescale the solution to the original grid
    % x1 = lB + (uB - lB).*x1_resc;
    % 
    % %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % %  Store
    % %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % 
    % vec_B_new_noDefault(ii,1) = x1;
    
    isRescaled = 0;
        
    [vec_V_new_noDefault(ii,1),vec_C_new_noDefault(ii,1),~,vec_QS_new_noDefault(ii,1),vec_QL_new_noDefault(ii,1)] = computeValueFunction(p,vecStates(ii,:),vec_B_new_noDefault(ii,1),Funs(Y_i_pos,Y_pos,MP_pos),Grid,IntGrid,isRescaled);
    
end
time_policy = toc;
fprintf('Period T-1 policy function computation done, took %6.2f seconds \n',time_policy)

for ii = 1:nStates_Default
    
    Y_i_pos     = find(Grid.Y_i == vecStates_Default(ii,1));
    Y_pos       = find(Grid.Y == vecStates_Default(ii,2));
    MP_pos      = find(Grid.MP == vecStates_Default(ii,3));   
    
    [vec_V_new_Default(ii,1),vec_C_new_Default(ii,1)] = computeValueFunction_Default(p,vecStates_Default(ii,:),Funs(Y_i_pos,Y_pos,MP_pos));    
    
end

% nd_B_new_noDefault_gridSearch = reshape(vec_B_new_noDefault,Grid.Size.B,Grid.Size.Y_i);
% 
% figure
% subplot(1,2,1)
% surf(Grid.Y_i,Grid.B,nd_B_new_noDefault_gridSearch)
% 
% subplot(1,2,2)
% surf(Grid.Y_i,Grid.B,nd_B_new_noDefault)

vec_V_new_Default = repmat(vec_V_new_Default',Grid.Size.B,1);
vec_V_new_Default = vec_V_new_Default(:);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Compute the continuation bond prices
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

vec_q_new_noDefault = zeros(nStates,Grid.Size.Mat);
vec_q_new_noDefault(:,1) = p.mu_L + (1-p.mu_L)*(p.z + vec_QL_new_noDefault);
vec_q_new_noDefault(:,2) = p.mu_S + (1-p.mu_S)*(p.z + vec_QS_new_noDefault);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Interpolate the value function and bond price functions on the
% expectations grid
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

Funs = struct;

mat_V_NoDefault = reshape(vec_V_new_noDefault,Grid.Size.all);
mat_V_Default = reshape(vec_V_new_Default,Grid.Size.all);

mat_q_L = reshape(vec_q_new_noDefault(:,1),Grid.Size.all);
mat_q_S = reshape(vec_q_new_noDefault(:,2),Grid.Size.all);

Funs.V_NoDefault = griddedInterpolant(Grid.cell(Grid.Size.all > 1),squeeze(mat_V_NoDefault),'makima','nearest');
Funs.V_Default = griddedInterpolant(Grid.cell(Grid.Size.all > 1),squeeze(mat_V_Default),'makima','nearest');
Funs.delta_V = griddedInterpolant(Grid.cell(Grid.Size.all > 1),squeeze(mat_V_NoDefault - mat_V_Default),'makima','nearest');

Funs.q_L = griddedInterpolant(Grid.cell(Grid.Size.all > 1),squeeze(mat_q_L),'makima','nearest');
Funs.q_S = griddedInterpolant(Grid.cell(Grid.Size.all > 1),squeeze(mat_q_S),'makima','nearest');

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Compute the future default threshold on (B,M,A_P)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

tic
[cdf_eps_threshold_int,cdf_eps_min,cdf_eps_max] = computeDefaultThreshold(p,vecNextStates,Funs.delta_V,Grid,IntGrid);
time_threshold = toc;
fprintf('Period T default threshold computation done, took %6.2f seconds \n',time_threshold)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Compute the bond prices and the expected value function
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

tic
[vec_EV,vec_Q(:,1),vec_Q(:,2),vec_EDF,vec_EX] = computeBondPrice(p,vecNextStates,Funs, ...
    cdf_eps_threshold_int,cdf_eps_min,cdf_eps_max, ...
    Grid,IntGrid);
time_expectations = toc;
fprintf('Period T-1 expectations computation done, took %6.2f seconds \n \n',time_expectations)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Store results
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

PolicyFunctions_exit.B              = vec_B_new_noDefault;
PolicyFunctions_exit.C_noDefault    = vec_C_new_noDefault;

ValueFunctions_exit.V_noDefault = vec_V_new_noDefault;
ValueFunctions_exit.V_Default = vec_V_new_Default;
ValueFunctions_exit.q = vec_q_new_noDefault;

ValueFunctions_exit.EX = vec_EX;
ValueFunctions_exit.EV = vec_EV;
ValueFunctions_exit.Q  = vec_Q;
ValueFunctions_exit.EDF  = vec_EDF;

end

