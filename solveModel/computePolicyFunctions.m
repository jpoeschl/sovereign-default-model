function [PolicyFunctions,ValueFunctions,out,vecStates,stored] = computePolicyFunctions(p, ...
    Grid,IntGrid,PolicyFunctions,ValueFunctions,ValueFunctions_next,opt,firmType,updatePolicies,updateDefaultThreshold)
%computePolicyFunctions finds the optimal firm policy

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Grid on B,Y_i,Y,MP for the value and policy functions outside default
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
[nd_B,nd_Y_i,nd_Y,nd_MP] = ndgrid(Grid.B,Grid.Y_i,Grid.Y,Grid.MP);

vecStates = [vec(nd_B) vec(nd_Y_i) vec(nd_Y) vec(nd_MP)];

nStates = size(vecStates,1);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Grid on B,Y_i,Y,MP for the value and policy functions in default
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
[nd_Y_i,nd_Y,nd_MP] = ndgrid(Grid.Y_i,Grid.Y,Grid.MP);

vecStates_Default = [vec(nd_Y_i) vec(nd_Y) vec(nd_MP)];

nStates_Default = size(vecStates_Default,1);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Grid on B,Y_i,Y,MP for the expected value and bond price functions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
[nd_B,nd_Y_i,nd_Y,nd_MP] = ndgrid(IntGrid.B,IntGrid.Y_i,IntGrid.Y,IntGrid.MP);

vecNextStates = [vec(nd_B) vec(nd_Y_i) vec(nd_Y) vec(nd_MP)];

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Choice Grid on B'
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

ChoiceGrid = IntGrid.B;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Preallocation and initialization of the main loop
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% value functions to check convergence
vec_EV_old = ValueFunctions.EV;
vec_EV_new = ValueFunctions.EV;

vec_EX_old = ValueFunctions.EX;
vec_EX_new = ValueFunctions.EX;

vec_Q_old = ValueFunctions.Q;
vec_Q_new = ValueFunctions.Q;

vec_EDF = ValueFunctions.EDF;

% preallocate error storage
storedEVerror = zeros(1,opt.maxIter);
storedQerror = zeros(1,opt.maxIter);

% preallocate stored policy functions for every iteration
stored = struct;
stored.B = zeros(nStates,opt.maxIter);
stored.C = zeros(nStates,opt.maxIter);
stored.V = zeros(nStates,opt.maxIter);
stored.qS = zeros(nStates,opt.maxIter);
stored.qL = zeros(nStates,opt.maxIter);

% initialize loop
iter = 1;
maxEVerror = 10;
maxQerror = 10;

maturity = 1;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% *Main loop*
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

while ((maxEVerror > opt.errorTolerance(1) || maxQerror > opt.errorTolerance(2)) && iter <= opt.maxIter && updatePolicies == 1) ...
        || (iter <= opt.maxIter && updatePolicies == 0)
        
    % time
    timer_all = tic;
    
    if opt.useOldSolution == 0
        maturity = maturity + 1;
        p.mu_L = max(1/maturity,p.mu_L_bar);
    else
        p.mu_L = p.mu_L_bar;
    end
            
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Interpolate the expected value function and bond prices
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    
    % reshape
    matEV = reshape(vec_EV_old,IntGrid.Size.all);
    matEX = reshape(vec_EX_old,IntGrid.Size.all);
    matQ = reshape(vec_Q_old,[IntGrid.Size.all IntGrid.Size.Mat]);
    
    % preallocate the struct array
    Funs = struct;
    Funs(Grid.Size.Y_i,Grid.Size.Y,Grid.Size.MP).EV = [];
    
    % one function for each exogenous state (saves interpolation time)
    for ii = 1:Grid.Size.Y_i
        for jj = 1:Grid.Size.Y
            for kk = 1:Grid.Size.MP

                Funs(ii,jj,kk).EV = griddedInterpolant(IntGrid.cell_choice(IntGrid.Size.choice > 1),squeeze(matEV(:,ii,jj)),'makima');
                Funs(ii,jj,kk).QL = griddedInterpolant(IntGrid.cell_choice(IntGrid.Size.choice > 1),squeeze(matQ(:,ii,jj,kk,1)),'makima');
                Funs(ii,jj,kk).QS = griddedInterpolant(IntGrid.cell_choice(IntGrid.Size.choice > 1),squeeze(matQ(:,ii,jj,kk,2)),'makima');
                Funs(ii,jj,kk).EX = griddedInterpolant(IntGrid.cell_choice(IntGrid.Size.choice > 1),squeeze(matEX(:,ii,jj,kk)),'makima');
                
            end
        end
    end
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Compute the value function and continuation bond prices on (L,B,M)
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    
    if updatePolicies == 1 && (iter <= opt.howard_start || mod(iter,opt.howard_step) == 0)
    
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        % Compute the new policy functions and value functions on the full grid
        % for the constrained firm
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        % calculate the revenue from bond issuance Q(B' - (1-mu)B)
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        
        vec_QB = vec_Q_new(:,1).*vecNextStates(:,1);
        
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
        
        vec_dQB_dB = vec_dQdB.*vecNextStates(:,1) + vec_Q_new(:,1);
        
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
        
        % preallocation of policy and value functions
        vec_B_new_noDefault = nd_B_new_noDefault(:);
        vec_C_new_noDefault = zeros(nStates,1);
        vec_V_new_noDefault = zeros(nStates,1);
        vec_QS_new_noDefault = zeros(nStates,1);
        vec_QL_new_noDefault = zeros(nStates,1);
        
        vec_V_new_Default = zeros(nStates_Default,1);
        vec_C_new_Default = zeros(nStates_Default,1);
        
        % vec_B_new_last = PolicyFunctions.B;
        
        for ii = 1:nStates
        
            Y_i_pos     = find(Grid.Y_i == vecStates(ii,2));
            Y_pos       = find(Grid.Y == vecStates(ii,3));
            MP_pos      = find(Grid.MP == vecStates(ii,4));
        
            % %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            % % Define the function handle for the numerical solver
            % %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            % 
            % isRescaled = 1;          
            % 
            % handle = @(x) -computeValueFunction(p,vecStates(ii,:),x,Funs(Y_i_pos,Y_pos,MP_pos),Grid,IntGrid,isRescaled);
            % 
            % lB = min(IntGrid.B);
            % uB = max(IntGrid.B);
            % 
            % lB_resc = zeros(size(lB));
            % uB_resc = ones(size(uB));
            % 
            %     %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            %     % Determine which initial guess to use
            %     %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            % 
            %     if iter == 1 || (mod(iter,25) == 0 && iter <= 100)
            % 
            %         use_grid = 1;
            %         use_last = 1;      
            % 
            %     else
            % 
            %         use_grid = 0;
            %         use_last = 1;
            % 
            %     end
            % 
            %     if use_last == 1
            % 
            %     %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            %     % use the solution from the previous iteration as initial
            %     % guess
            %     %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            % 
            %         guess_last = vec_B_new_last(ii,1);
            % 
            %         %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            %         % Scale the guess and the bounds to be between 0 and 1
            %         %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            %         guess_last_resc = (guess_last - lB)./(uB - lB);
            % 
            %         %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            %         % Move the guess into the inside of the choice space
            %         %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            % 
            %         % if the guess is at the boundary, move it into the interior            
            %         guess_last_resc(guess_last_resc <= offset) = offset;
            %         guess_last_resc(guess_last_resc >= 1+offset) = 1 - offset;
            % 
            %         %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            %         % the most important part :) : find the solution
            %         %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            %         [x_last_resc,fVal_last] = fminsearchbnd(handle,guess_last_resc,lB_resc,uB_resc,options);
            % 
            %         %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            %         % rescale the solution to the original grid
            %         %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            %         x_last = lB + (uB - lB).*x_last_resc;
            % 
            %         %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            %         % solution diagnostics
            %         % if 
            %         % 1) no solution is found or 
            %         % 2) the solution is a corner solution, or
            %         % 3) the policy function is not converged
            %         % use a grid to find an alternative initial guess
            %         %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            % 
            %         if isnan(fVal_last) || ...
            %            (max(abs(x_last_resc - guess_last_resc)) > 1e-2)
            % 
            %             use_grid = 1;
            %             use_last = 1;
            % 
            %         end
            % 
            %     end
            % 
            %     if use_grid == 1
            % 
            %     %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            %     % find an initial guess using a grid and then compute the
            %     % solution afterwards
            %     %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            % 
            %     %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            %     % extend the choice grid to include the no lt debt issuance
            %     % choice
            %     %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% 
            % 
            %         ChoiceGrid1 = [ChoiceGrid; (1-p.mu_L)*vecStates(ii,1)];
            % 
            %         %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            %         % rescale the choice grid to be between 0 and 1               
            %         %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            %         nChoices = size(ChoiceGrid1,1);
            % 
            %         lB_grid = repmat(lB,nChoices,1);
            %         uB_grid = repmat(uB,nChoices,1);
            % 
            %         ChoiceGrid1_resc = (ChoiceGrid1 - lB_grid)./(uB_grid - lB_grid);
            % 
            %         % remove points from the choice grid that are below the
            %         % lower bound (this can happen for capital, as the lower
            %         % bound for the grid is below the lower bound specified in
            %         % the solver
            % 
            %         ChoiceGrid1 = ChoiceGrid1(ChoiceGrid1_resc(:,1) >= 0,:);
            %         ChoiceGrid1_resc = ChoiceGrid1_resc(ChoiceGrid1_resc(:,1) >= 0,:);         
            % 
            %         %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            %         % find a good starting point on a grid
            %         %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%            
            % 
            %         [V_grid] = handle(ChoiceGrid1_resc);
            % 
            %         [~,minPos_grid] = min(V_grid);
            % 
            %         %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            %         %  Compute a solution on a grid
            %         %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            % 
            %         % note that the position of the optimum is the same for the
            %         % original and the rescaled choice grid
            %         guess_grid = ChoiceGrid1(minPos_grid,:);
            % 
            %         %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            %         % Scale the guess and the bounds to be between 0 and 1
            %         %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            %         guess_grid_resc = (guess_grid - lB)./(uB - lB);
            % 
            %         %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            %         % Move the guess into the inside of the choice space
            %         %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            % 
            %         % if the guess is at or close to the boundary, move it into the interior            
            %         guess_grid_resc(guess_grid_resc <= offset) = offset;
            %         guess_grid_resc(guess_grid_resc >= 1 - offset) = 1 - offset;       
            % 
            %         %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            %         % the most important part: find the solution
            %         %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            %         [x_grid_resc,fVal_grid] = fminsearchbnd(handle,guess_grid_resc,lB_resc,uB_resc,options);
            % 
            %         %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            %         % rescale the solution to the original grid
            %         %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            %         x_grid = lB + (uB - lB).*x_grid_resc;
            % 
            %     end
            % 
            %     %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            %     % Select the solution
            %     %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            % 
            %     if use_grid == 1 && use_last == 1
            % 
            %         if fVal_grid < fVal_last || isnan(fVal_last)
            %             Choices_out = x_grid;
            %         else
            %             Choices_out = x_last;
            %         end
            % 
            %     elseif use_grid == 1 && use_last == 0 
            % 
            %         Choices_out = x_grid;
            % 
            %     elseif use_grid == 0 && use_last == 1
            % 
            %         Choices_out = x_last; 
            % 
            %     else          
            % 
            %         disp('No Solution Computed')
            % 
            %     end
            % 
            % %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            % % Store
            % %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            % 
            % vec_B_new_noDefault(ii,1) = Choices_out;
        
            isRescaled = 0;
        
            [vec_V_new_noDefault(ii,1),vec_C_new_noDefault(ii,1),~,vec_QS_new_noDefault(ii,1),vec_QL_new_noDefault(ii,1)] = computeValueFunction(p,vecStates(ii,:),vec_B_new_noDefault(ii,1),Funs(Y_i_pos,Y_pos,MP_pos),Grid,IntGrid,isRescaled);
        
        end
        
        for ii = 1:nStates_Default
            
            Y_i_pos     = find(Grid.Y_i == vecStates_Default(ii,1));
            Y_pos       = find(Grid.Y == vecStates_Default(ii,2));
            MP_pos      = find(Grid.MP == vecStates_Default(ii,3));   
            
            [vec_V_new_Default(ii,1),vec_C_new_Default(ii,1)] = computeValueFunction_Default(p,vecStates_Default(ii,:),Funs(Y_i_pos,Y_pos,MP_pos));    
            
        end
        
        vec_V_new_Default = repmat(vec_V_new_Default',Grid.Size.B,1);
        vec_V_new_Default = vec_V_new_Default(:);  

    else
        
        % if not searching for the policy functions, use the policy
        % functions from a previous solution
        
        vec_B_new_noDefault = PolicyFunctions.B;
        
        isRescaled = 0;
        
        parfor ii = 1:nStates
            
            Y_i_pos     = find(Grid.Y_i == vecStates(ii,2));
            Y_pos       = find(Grid.Y == vecStates(ii,3));
            MP_pos      = find(Grid.MP == vecStates(ii,4));
            
            Choices_out = vec_B_new_noDefault(ii);
           
            [vec_V_new_noDefault(ii,1), ...
                vec_C_new_noDefault(ii,1), ...
                ~, ...
                vec_QS_new_noDefault(ii,1), ...
                vec_QL_new_noDefault(ii,1)] = computeValueFunction(p,vecStates(ii,:),Choices_out,Funs(Y_i_pos,Y_pos,MP_pos),Grid,IntGrid,isRescaled);
            
        end
        
    end
        
    if iter == 1 && updatePolicies == 1
        time_policy = toc;
        fprintf('Iteration %d: Policy function computation done, took %6.2f seconds \n',iter,time_policy)
    end
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Compute the continuation bond prices
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    vec_q_new_noDefault = zeros(nStates,Grid.Size.Mat);
    vec_q_new_noDefault(:,1) = p.mu_L + (1-p.mu_L)*(p.z + vec_QL_new_noDefault);
    vec_q_new_noDefault(:,2) = p.mu_S + (1-p.mu_S)*(p.z + vec_QS_new_noDefault);
    
    if strcmp(firmType,'young') == 1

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

        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        % Compute the bond prices and the expected value function
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        if iter == 1
            tic
        end
        
        [vec_EV_new,vec_Q_new(:,1),vec_Q_new(:,2),vec_EDF,vec_EX_new] = computeBondPrice(p,vecNextStates,Funs, ...
            cdf_eps_threshold_int,cdf_eps_min,cdf_eps_max, ...
            Grid,IntGrid);
        
        if iter == 1
            time_expectation = toc;
            fprintf('Iteration %d: Expectation computation done, took %6.2f seconds \n',iter,time_expectation)
        end

        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        % Compute Errors
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

        EVerror = abs((vec_EV_new - vec_EV_old))./(1 + abs(vec_EV_old));
        Qerror = abs((vec_Q_new - vec_Q_old))./(1 + abs(vec_Q_old));
        
        if updateDefaultThreshold == 0 && updatePolicies == 0
            
            maxEVerror = 0;
            maxQerror = max(max(Qerror));
        
        else
            
            maxEVerror = max(EVerror);
            maxQerror = max(max(Qerror));
            
        end      

        storedEVerror(iter) = maxEVerror;
        storedQerror(iter) = maxQerror;
        
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        % Display Output
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

        elapsedTime = toc(timer_all);
        
        if mod(iter,100) == 0 || iter <= 5 || opt.verbose == 1

            fprintf('Iteration %d took %6.2f seconds \n',iter,elapsedTime)
            fprintf('Maximum value function error: %8.6f \n', ...
                maxEVerror)
            fprintf('Maximum bond price error: %8.6f \n \n', ...
                maxQerror)
        
        end
        
        if iter > 50
            if mean(storedEVerror(iter-10:iter)) >= storedEVerror(iter-50)
                fprintf('Stopping because the model does not converge \n')
                break
            end
        end
        
        if opt.howard_step > 1 && iter > opt.howard_start && mod(iter,opt.howard_step) > 0
            
            maxEVerror = 10;
            
        end
        
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        % Update
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        
        if iter <= opt.attenuation_start
            updatingWeightQ = opt.updatingWeightQ;
        else
            updatingWeightQ = opt.updatingWeightQ_att;
        end
        updatingWeightE = 1;

        vec_EV_old = updatingWeightE*vec_EV_new + (1-updatingWeightE)*vec_EV_old;
        vec_EX_old = updatingWeightE*vec_EX_new + (1-updatingWeightE)*vec_EX_old;
        vec_Q_old = updatingWeightQ*vec_Q_new + (1-updatingWeightQ)*vec_Q_old;  
        
    end

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Store results
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    
    PolicyFunctions.B = vec_B_new_noDefault;
    PolicyFunctions.C_noDefault = vec_C_new_noDefault;
    PolicyFunctions.C_Default = vec_C_new_Default; 
    
    ValueFunctions.V_noDefault = vec_V_new_noDefault;
    ValueFunctions.V_Default = vec_V_new_Default;
    ValueFunctions.q = vec_q_new_noDefault;
    
    ValueFunctions.EX = vec_EX_new;
    ValueFunctions.EV = vec_EV_new;
    ValueFunctions.Q  = vec_Q_new;
    ValueFunctions.EDF = vec_EDF;
    
    stored.B(:,iter) = vec_B_new_noDefault(:);
    stored.C(:,iter) = vec_C_new_noDefault(:);
    
    stored.V(:,iter) = vec_V_new_noDefault(:);
    stored.qS(:,iter) = vec_q_new_noDefault(:,1);
    stored.qL(:,iter) = vec_q_new_noDefault(:,2);

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Save Results of Current Iteration
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    if mod(iter,50) == 0
        save(strcat('./Results/iteration_',num2str(iter),'.mat'), ...
            'PolicyFunctions','ValueFunctions','storedEVerror','storedQerror')
    end

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Update Iteration Counter
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    iter = iter + 1;
    
end

%% information about convergence

out = struct;
out.iter = iter;
out.maxQerror = maxQerror;
out.maxEVerror = maxEVerror;