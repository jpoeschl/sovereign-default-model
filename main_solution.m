%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Sovereign default model
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%--------------------------------------------------------------------------
% clear the workspace and run the startup script
%--------------------------------------------------------------------------
clear

totalTime = tic;

%--------------------------------------------------------------------------
% add subdirectories to the path
%--------------------------------------------------------------------------
addpath('./solveModel')
addpath('./simulateModel')
addpath('./Functions')
addpath('./Data')
addpath('./Functions/altmany-export_fig-5b3965b')
addpath('./Functions/CompEcon Toolbox/CEtools')
addpath('./Functions/FMINSEARCHBND')
addpath('./Functions/eliduenisch-latexTable-5212622')

%--------------------------------------------------------------------------
% specify which model version to run
% Arellano is the only working option :(
%--------------------------------------------------------------------------

version_names = {
        'Arellano', ...
    };

%%
%--------------------------------------------------------------------------
% open a parallel pool 
%--------------------------------------------------------------------------
my_pool = gcp('nocreate');

clust = parcluster;

if isempty(my_pool)
    
    parpool(clust.NumWorkers)
    
end

%%
for ii = 1:length(version_names)
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %% Select Model Version
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    modelVersion = version_names{ii};
    
    opt = struct;
    opt.oldSolutionName     = version_names{ii};
    
    fprintf('Welcome back! \n')
    fprintf(strcat('The model version is: ',modelVersion,'\n \n'))

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %% Specify options for the solution and simulation
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    
    opt.errorTolerance      = [1e-6 1e-6];  %precision of the solution
    opt.maxIter             = 500;           % maximum number of iterations
    opt.updatingWeightQ     = 1;            % how fast the bond price updates without attenuation
    opt.updatingWeightQ_att = 0.5;          % how fast the bond price updates with attenuation
    opt.verbose             = 1;            % whether output is displayed at every iteration or not
    opt.choiceGrid          = 400;           % dimension of the debt choice grid
    opt.stateGrid           = [opt.choiceGrid 15 1 1];  % dimension of the state grid [b Y_i Y M] 
    opt.n_eta_Y_i           = 15;
    opt.solveModel          = 1;            % whether the model is solved or not
    opt.simulateModel       = 1;            % whether the model is simulated or not
    opt.overWriteInitGuess  = 1;            % whether the initial guess will be overwritten
    
    if strcmp(modelVersion,'Arellano') == 1
        opt.upperBounds         = 2.5;          % upper bounds for the debt state variables
        opt.lowerBounds         = -3.5;            % lower bounds for the debt state variables
    elseif strcmp(modelVersion,'Chatterjee-Eyigungor') == 1
        opt.upperBounds         = 1.35;          % upper bounds for the debt state variables
        opt.lowerBounds         = 0;            % lower bounds for the debt state variables
    end
    
    opt.useInitGuess        = 1;            % whether the stored initial guess from a previous solution is used
    opt.useOldSolution      = 0;            % whether the actual previous solution is used
    opt.howard_step         = 1;            % whether howard's improvement algorithm is used 1 = not used >1 = number of improvement steps
    opt.howard_start        = 50;           % whether howard's improvement algorithm is used
    opt.attenuation_start   = 250;          % start for the attenuation of the bond price
    opt.riskFreeBondPrices  = 0;            % whether risk neutral bond prices are computed or not
    opt.num_quadrature_nodes = 15;
    opt.interpolation_method = 'makima';
    opt.extrapolation_method = 'nearest';
    opt.nEconomies              = 1000;
    opt.nPeriods                = 1000;

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %% Old Solution
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    
    if opt.useOldSolution == 1
                
        % check existence of the previous solution
        if exist(strcat('./Results/results_',opt.oldSolutionName,'.mat'),'file') == 2
        
            load(strcat('./Results/results_',opt.oldSolutionName,'.mat'),'Pols','Vals','Grid','IntGrid')

            OldGrid = Grid;
            OldIntGrid = IntGrid;
            save(strcat('initialGuess.mat'),'Pols','Vals','OldGrid','OldIntGrid')
        
        end

    end
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %% Parameters and Functional Form
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    p = setParams(modelVersion);
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %% Grids
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    [Grid,IntGrid] = setupGrid(p,opt);
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %% Solve the Model
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    
    
    if opt.solveModel == 1
        
        fprintf('Solving the model now \n \n')

        [Pols,Vals] = solveModel(p,Grid,IntGrid,opt,modelVersion);

    else      

        load(strcat('./Results/','results','_',modelVersion,'.mat'))          

    end

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %% Simulate the Model
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    if opt.simulateModel == 1
                
        fprintf('Simulating the model now \n \n')
        
        p.mu_L = p.mu_L_bar;
        
        Grid.Mat = [p.mu_L p.mu_S];
        IntGrid.Mat = [p.mu_L p.mu_S]; 
        
        [TimeSeries,Functions] = simulateModel(p,Pols,Vals,Grid,IntGrid,opt);
                                        
    end

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% plot policy functions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

plotPolicies(p,Pols,Vals,Grid,IntGrid)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% compare simulated moments to other papers
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

table_1 = compare_moments(TimeSeries);

disp(table_1)

%%
elapsedTime = toc(totalTime);

fprintf('All done! It took %6.2f minutes \n',elapsedTime/60)
fprintf('I hope the results look nice :) \n \n')
