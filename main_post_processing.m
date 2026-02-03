% takes a model solution and computes all model output

clear
close all

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% add folders
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

addpath('./solveModel')
addpath('./simulateModel')
addpath('./Functions')
addpath('./Data')
addpath('./Functions/altmany-export_fig-5b3965b')
addpath('./Functions/CompEcon Toolbox/CEtools')
addpath('./Functions/FMINSEARCHBND')
addpath('./Functions/eliduenisch-latexTable-5212622')

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% load the solution
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

load('./Results/results_em_baseline.mat')

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% convergence diagnostics
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

errorDiagnosis(p,out,stored,vecStates);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% policy functions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

simple_plot(p,Pols,Vals,Grid,IntGrid);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% monte carlo simulation
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

[TimeSeries,Functions] = simulateModel(p,Pols,Vals,Grid,IntGrid);
        
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% tables
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

Tables = constructTables(p,TimeSeries,Grid);

exportTables_creditSpreads(Tables);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% plots based on tables
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

compare_spreads_model_data(Tables);

plotPoliciesDistanceToDefault(Tables);

plotLifeCycle(Tables);

plotSpreads(Grid,Tables);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% plots based on simulation
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

plotWithDensity(p,Grid,IntGrid,Pols,Vals,TimeSeries);

defaultEventStudy(p,TimeSeries);

plotTimeSeries(Grid,TimeSeries);

plotStateSpaceBounds(p,Grid,TimeSeries);

plotPoliciesAcrossDistribution(p,Grid,TimeSeries);

plot_policies_across_cycle_and_distribution(p,Grid,TimeSeries);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% tables based on multiple solutions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

version_names = {
        'em_baseline', ...
        'em_no_investment', ... % switching off investment
        'em_risk_neutral', ... % switching off the SDF
        'em_no_eic', ... % switching off the equity issuance costs
        'em_no_dic', ... % switching off the debt issuance costs
        'em_constant_volatility', ... % switch off the counter-cyclicality of the volatility
        'em_constant_recovery' ... % switch off the counter-cyclicality of the recovery value
        'em_constant_risk_aversion', ... % switching off the countercyclicality of the SDF
        'lt_baseline', ... % switching off lt debt
        'st_baseline', ... % switching off st debt
        'em_no_leverage_constraint', ... % switching off the leverage constraint
        'em_full_recovery', ... % full recovery in default
        'em_zero_recovery', ... % zero recovery in default
        'no_financial_frictions', ... % switch off everything
    };

model_robustness_table(version_names);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% figures based on multiple solutions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

version_names = {
        'em_baseline', ...
        'em_lower_phi_1', ...
        'em_higher_phi_1', ...
        'em_lower_xi_1_S', ...
        'em_higher_xi_1_S', ...
        'em_lower_xi_1_L', ...
        'em_higher_xi_1_L', ...
        'em_lower_psi_0', ...
        'em_higher_psi_0', ...
        'em_lower_sigma_A_T', ...
        'em_higher_sigma_A_T', ...
        'em_lower_chi', ...
        'em_higher_chi', ...
        'em_lower_alpha_0', ...
        'em_higher_alpha_0', ...
        'em_lower_zeta', ...
        'em_higher_zeta', ...
        'em_lower_gamma_0', ...
        'em_higher_gamma_0', ...
        'em_lower_gamma_1', ...
        'em_higher_gamma_1', ...
    };

calibration_sensitivity(version_names);