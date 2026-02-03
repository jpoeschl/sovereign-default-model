function Functions = interpolateForSimulation(PolicyFunctions,ValueFunctions,Grid,IntGrid,firmType)
%INTERPOLATEFORSIMULATION Summary of this function goes here
%   Detailed explanation goes here

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% reshape
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

ndBChoice = reshape(PolicyFunctions.B,Grid.Size.all);
ndV_noDefault = reshape(ValueFunctions.V_noDefault,Grid.Size.all);
ndV_Default = reshape(ValueFunctions.V_Default,Grid.Size.all);

ndQ = reshape(ValueFunctions.Q,[IntGrid.Size.all,IntGrid.Size.Mat]);
ndEV = reshape(ValueFunctions.EV,IntGrid.Size.all);
ndEX = reshape(ValueFunctions.EX,IntGrid.Size.all);
ndEDF = reshape(ValueFunctions.EDF,IntGrid.Size.all);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% interpolate
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

Functions = struct;

Functions.debtChoice = griddedInterpolant(Grid.cell(Grid.Size.all > 1), ...
   squeeze(ndBChoice),'makima','nearest');

Functions.V_noDefault = griddedInterpolant(Grid.cell(Grid.Size.all > 1), ...
   squeeze(ndV_noDefault),'makima','nearest');

Functions.V_Default = griddedInterpolant(Grid.cell(Grid.Size.all > 1), ...
   squeeze(ndV_Default),'makima','nearest');

Functions.Q = griddedInterpolant([IntGrid.cell(IntGrid.Size.all > 1),{IntGrid.Mat}], ...
   squeeze(ndQ),'makima');

Functions.EV = griddedInterpolant(IntGrid.cell(IntGrid.Size.all > 1), ...
   squeeze(ndEV),'makima');

Functions.EX = griddedInterpolant(IntGrid.cell(IntGrid.Size.all > 1), ...
   squeeze(ndEX),'makima');

Functions.EDF = griddedInterpolant(IntGrid.cell(IntGrid.Size.all > 1), ...
   squeeze(ndEDF),'makima');

end

