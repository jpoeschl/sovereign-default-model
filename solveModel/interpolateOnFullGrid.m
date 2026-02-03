function x_new = interpolateOnFullGrid(x_reduced,Grid,vecStates)
        
    x_reduced = squeeze(reshape(x_reduced,1,Grid.Size.B,Grid.Size.M,Grid.Size.A_P,1,Grid.Size.K));

    int_fun = griddedInterpolant({Grid.B,Grid.M,Grid.L},x_reduced);

    x_new = int_fun(vecStates([2 3 6]));
    
end