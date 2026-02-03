function [Grid,IntGrid] = setupGrid(p,opt)

% preallocate the grid structures
Grid = struct;
Grid.Size = struct;

%--------------------------------------------------------------------------
% get the grid sizes from the opt structure
%--------------------------------------------------------------------------
% state space:
% B: debt
% Y_i: 
% Y: 
% M: 
%--------------------------------------------------------------------------

Grid.Size.all   = opt.stateGrid;
Grid.Size.exo   = prod(opt.stateGrid([2 3 4]));
Grid.Size.B     = opt.stateGrid(1);     % debt
Grid.Size.Y_i   = opt.stateGrid(2);     % country-specific persistent income shock
Grid.Size.Y     = opt.stateGrid(3);     % foreign persistent income shock
Grid.Size.MP    = opt.stateGrid(4);     % foreign persistent monetary policy shock
Grid.Size.Mat   = 2;                    % maturities

%--------------------------------------------------------------------------
% 2.1) Exogenous Variables
%--------------------------------------------------------------------------

%--------------------------------------------------------------------------
% country-specific persistent income shock
%--------------------------------------------------------------------------
if Grid.Size.Y_i > 1
    [Grid.Y_i,Grid.trans_Y_i] = ...
        markov_ar(p.mu_Y_i,p.sigma_Y_i,p.lambda_Y_i,p.rho_Y_i,Grid.Size.Y_i);
else
    Grid.Y_i = 0;
    Grid.trans_Y_i = 1;
end

%--------------------------------------------------------------------------
% foreign persistent income shock
%-------------------------------------------------------------------------- 
if Grid.Size.Y > 1
    [Grid.Y,Grid.trans_Y] = ...
        markov_ar(p.mu_Y,p.sigma_Y,p.lambda_Y,p.rho_Y,Grid.Size.Y);
else
    Grid.Y = 0;
    Grid.trans_Y = 1;
end

%--------------------------------------------------------------------------
% foreign persistent monetary policy shock
%-------------------------------------------------------------------------- 
if Grid.Size.MP > 1
    [Grid.MP,Grid.trans_MP] = ...
        markov_ar(p.mu_MP,p.sigma_MP,p.lambda_MP,p.rho_MP,Grid.Size.MP);
else
    Grid.MP = 0;
    Grid.trans_MP = 1;
end

%--------------------------------------------------------------------------
% joint transition matrix to all shocks
%--------------------------------------------------------------------------
Grid.trans_exo = kron(kron(Grid.trans_MP,Grid.trans_Y),Grid.trans_Y_i);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% 2.2) Endogenous Variables
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

lowerBound_B = opt.lowerBounds;
upperBound_B = opt.upperBounds;

if lowerBound_B < 0 && upperBound_B > 0
    
    if mod(Grid.Size.B,2) == 0
        grid_1 = generateGrid(lowerBound_B,0,Grid.Size.B/2,'top');
        grid_2 = generateGrid(0,upperBound_B,Grid.Size.B/2+1,'bottom');
    
        Grid.B   = [grid_1; grid_2(2:end)];
    else
        grid_1 = generateGrid(lowerBound_B,0,(Grid.Size.B+1)/2,'top');
        grid_2 = generateGrid(0,upperBound_B,(Grid.Size.B+1)/2,'bottom');
    
        Grid.B   = [grid_1; grid_2(2:end)];
    end
    

else

    Grid.B   = generateGrid(lowerBound_B,upperBound_B,Grid.Size.B,'top');
    
end

Grid.Mat = [p.mu_L p.mu_S];

Grid.cell = {Grid.B,Grid.Y_i,Grid.Y,Grid.MP};

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% 2.3) Grid for the Expectations
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

IntGrid = Grid;

% get the grid sizes from the opt structure
IntGrid.Size.all = [opt.choiceGrid Grid.Size.Y_i Grid.Size.Y Grid.Size.MP];
IntGrid.Size.choice = opt.choiceGrid;
IntGrid.Size.B= opt.choiceGrid(1,1);
IntGrid.Size.eta_Y_i = opt.n_eta_Y_i;

if lowerBound_B < 0 && upperBound_B > 0
    
    if mod(IntGrid.Size.B,2) == 0
        grid_1 = generateGrid(lowerBound_B,0,IntGrid.Size.B/2,'top');
        grid_2 = generateGrid(0,upperBound_B,IntGrid.Size.B/2+1,'bottom');
    
        IntGrid.B   = [grid_1; grid_2(2:end)];
    else
        grid_1 = generateGrid(lowerBound_B,0,(IntGrid.Size.B+1)/2,'top');
        grid_2 = generateGrid(0,upperBound_B,(IntGrid.Size.B+1)/2,'bottom');
    
        IntGrid.B   = [grid_1; grid_2(2:end)];
    end

else

    IntGrid.B = generateGrid(lowerBound_B,upperBound_B,IntGrid.Size.B,'top');
    
end

IntGrid.cell_choice = {IntGrid.B};
IntGrid.cell = {IntGrid.B,IntGrid.Y_i,IntGrid.Y,IntGrid.MP};