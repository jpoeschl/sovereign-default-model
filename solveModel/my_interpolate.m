function [int_vals,int_fun] = my_interpolate(fun,Grid,IntGrid)

ndValueFunction = reshape(fun,Grid.Size.all);

int_fun = griddedInterpolant(Grid.cell(Grid.Size.all > 1),squeeze(ndValueFunction),'linear');
    
int_vals = int_fun(IntGrid.cell(Grid.Size.all > 1));