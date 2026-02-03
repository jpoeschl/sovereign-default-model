function [TS,Functions] = simulateModel(p,Pols,Vals,Grid,IntGrid,opt)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Set the seed
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
rng(1)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% interpolate the policy and value functions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
Functions.exit = interpolateForSimulation(Pols.exitFirm,Vals.exitFirm,Grid,IntGrid,'young');
Functions.young = interpolateForSimulation(Pols.youngFirm,Vals.youngFirm,Grid,IntGrid,'young');

%% simulate the model, possibly many times

nBurnIn = 1000;
nPeriods = opt.nPeriods;
nEconomies = opt.nEconomies;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Draw Shocks
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% idiosyncratic income shocks
eps_Y_i = randn(nPeriods+nBurnIn,nEconomies);

% eps_Y_i = zeros(nQuarters+nBurnIn,nFirms);
% for ii = 1:nFirms
%     eps_Y_i(:,ii) = simulateMarkovChain(Grid.Y_i(floor((Grid.Size.Y_i + 1)/2)), ...
%     Grid.Y_i,Grid.trans_Y_i,nQuarters+nBurnIn);
% end

% aggregate income shocks
eps_Y = simulateMarkovChain(Grid.Y(floor((Grid.Size.Y + 1)/2)), ...
    Grid.Y,Grid.trans_Y,nPeriods+nBurnIn);

% index associated with the aggregate shock
idx_Y = zeros(nPeriods+nBurnIn,1);

for ii = 1:Grid.Size.Y
   idx_Y(eps_Y == Grid.Y(ii)) = ii;
end

Shocks.eps_Y_i = eps_Y_i;
Shocks.eps_Y = eps_Y;
Shocks.idx_Y = idx_Y;
Shocks.exclusion = rand(nPeriods+nBurnIn,nEconomies);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Simulation
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

tic
TS = monteCarloSimulation(p, ...
    Functions,Shocks,nEconomies,nPeriods,nBurnIn,Grid,IntGrid);
elapsedTimeSim = toc;

fprintf('Simulation with %d firms and %d quarters took %4.2f seconds \n',nEconomies,nPeriods,elapsedTimeSim)
