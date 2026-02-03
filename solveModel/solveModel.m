function [Pols,Vals,vecStates,out] = solveModel(p,Grid,IntGrid,opt,modelVersion)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% t=T and t=T-1 value functions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

[Pols.exitFirm,Vals.exitFirm,Vals.lastFirm] = computeExitFirmPolicy(p,Grid,IntGrid);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% YOUNG FIRM - INITIAL GUESS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

Pols_stored = Pols;
Vals_stored = Vals;

Pols.youngFirm = Pols.exitFirm;
Vals.youngFirm = Vals.exitFirm;

if opt.useInitGuess == 1 && exist('initialGuess.mat','file') == 2
    
    Pols_T0 = Pols;
    Vals_T0 = Vals;
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % load old results
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    load('initialGuess.mat')
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % interpolate old results on new grid
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    
    %----------------------------------------------------------------------
    % Policy functions
    %----------------------------------------------------------------------
    Pols.youngFirm.B = vec(my_interpolate(Pols.youngFirm.B,OldGrid,Grid));
    
    %----------------------------------------------------------------------
    % Value function
    %----------------------------------------------------------------------
    Vals.youngFirm.V_noDefault = vec(my_interpolate(Vals.youngFirm.V_noDefault,OldGrid,Grid));
    Vals.youngFirm.V_Default = vec(my_interpolate(Vals.youngFirm.V_Default,OldGrid,Grid));
    
    %----------------------------------------------------------------------
    % Bond repayment
    %----------------------------------------------------------------------
    q_Vals = zeros(prod(Grid.Size.all),OldGrid.Size.Mat);
    
    for ii = 1:OldGrid.Size.Mat
        q_Vals(:,ii)   = vec(my_interpolate(Vals.youngFirm.q(:,ii),OldGrid,Grid));
    end
    
    nd_q_Vals = reshape(q_Vals,[Grid.Size.all OldGrid.Size.Mat]);
    
    int_q_Vals = griddedInterpolant([Grid.cell(Grid.Size.all > 1) {OldGrid.Mat}],squeeze(nd_q_Vals));
    
    q_Vals = reshape(int_q_Vals([Grid.cell(Grid.Size.all > 1) {Grid.Mat}]),prod(Grid.Size.all),Grid.Size.Mat);
    
    Vals.youngFirm.q = q_Vals;
    
    %----------------------------------------------------------------------
    % Expected value function
    %----------------------------------------------------------------------
    Vals.youngFirm.EV     = vec(my_interpolate(Vals.youngFirm.EV,OldIntGrid,IntGrid));
    Vals.youngFirm.EX     = vec(my_interpolate(Vals.youngFirm.EX,OldIntGrid,IntGrid));
    
    %----------------------------------------------------------------------
    % Bond price
    %----------------------------------------------------------------------
    Q_Vals = zeros(prod(IntGrid.Size.all),OldIntGrid.Size.Mat);
    
    for ii = 1:OldGrid.Size.Mat
        Q_Vals(:,ii)   = vec(my_interpolate(Vals.youngFirm.Q(:,ii),OldIntGrid,IntGrid));
    end
    
    nd_Q_Vals = reshape(Q_Vals,[IntGrid.Size.all,OldIntGrid.Size.Mat]);
    
    int_Q_Vals = griddedInterpolant([IntGrid.cell(IntGrid.Size.all > 1) {OldIntGrid.Mat}],squeeze(nd_Q_Vals));
    
    Q_Vals = reshape(int_Q_Vals([IntGrid.cell(IntGrid.Size.all > 1) {IntGrid.Mat}]), ...
        prod(IntGrid.Size.all),IntGrid.Size.Mat);
    
    Vals.youngFirm.Q = Q_Vals;
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % restore the overwritten value and policy functions of other firms
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    
    Pols.exitFirm = Pols_stored.exitFirm;
    Vals.exitFirm = Vals_stored.exitFirm;
    Vals.lastFirm = Vals_stored.lastFirm;
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % check if the guess is closer to the solution than the T0 policy
    % function
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    
    % do one iteration using the initial guess
    Pols_guess = Pols;
    Vals_guess = Vals;
    opt_guess = opt;
    opt_guess.maxIter = 1;   
    
    updatePolicies = 1;
    updateDefaultThreshold = 1;

    [~,~,out_guess.youngFirm] = computePolicyFunctions(p,Grid,IntGrid,Pols_guess.youngFirm,Vals_guess.youngFirm,Vals_guess.lastFirm,opt_guess,'young',updatePolicies,updateDefaultThreshold);
    
    % do one iteration using the T0 policy function
    opt_T0 = opt;
    opt_T0.maxIter = 1;   
    
    updatePolicies = 1;
    updateDefaultThreshold = 1;

    [~,~,out_T0.youngFirm] = computePolicyFunctions(p,Grid,IntGrid,Pols_T0.youngFirm,Vals_T0.youngFirm,Vals_T0.lastFirm,opt_T0,'young',updatePolicies,updateDefaultThreshold);
    
    % check whether the guess or the T0 policy function deliver the smaller
    % value function error
    if out_T0.youngFirm.maxEVerror < out_guess.youngFirm.maxEVerror
        
        Pols = Pols_T0;
        Vals = Vals_T0;
        
    else
    
        Pols = Pols_guess;
        Vals = Vals_guess;
        
    end
    
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% YOUNG FIRM - Compute policy functions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

totalTime1 = tic;

updatePolicies = 1;
updateDefaultThreshold = 1;

[Pols.youngFirm,Vals.youngFirm,out.youngFirm,vecStates,stored] = computePolicyFunctions(p,Grid,IntGrid,Pols.youngFirm,Vals.youngFirm,Vals.lastFirm,opt,'young',updatePolicies,updateDefaultThreshold);

elapsedTime = toc(totalTime1);

fprintf('Solving the young firm''s problem took %6.2f seconds \n',elapsedTime)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Save Optimal Policy Functions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

save(strcat('./Results/','results','_',date,'_',modelVersion,'.mat'), ...
    'p','Grid','IntGrid','Pols','Vals','vecStates','out','stored')

save(strcat('./Results/','results','_',modelVersion,'.mat'), ...
    'p','Grid','IntGrid','Pols','Vals','vecStates','out','stored')

save(strcat('./Results/','results_latest.mat'), ...
    'p','Grid','IntGrid','Pols','Vals','vecStates','out')

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Save Initial Guess
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

if opt.overWriteInitGuess == 1
    OldGrid = Grid;
    OldIntGrid = IntGrid;
    save(strcat('initialGuess.mat'), ...
        'Pols','Vals', ...
        'OldGrid','OldIntGrid')
end