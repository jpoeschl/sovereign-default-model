function [int_vals,int_fun] = my_interpolate_small_grid(fun,Grid,IntGrid)

ndValueFunction = reshape(fun,Grid.Size.B,Grid.Size.M,Grid.Size.L);

int_fun = griddedInterpolant({Grid.B,Grid.M,Grid.L},ndValueFunction,'makima');
    
int_vals = int_fun({IntGrid.B,IntGrid.M,IntGrid.L});