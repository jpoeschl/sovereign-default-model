function [cdf_eps_threshold_int,cdf_eps_min,cdf_eps_max,Y_i_threshold] = computeDefaultThreshold(p,nextStates_bop,VF_Int,Grid,IntGrid)
% compute the default threshold on beginning of period state (bM,A_P,L)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Reduced grid with only B, Y, and MP
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

[nd_B,nd_Y,nd_MP] = ndgrid(IntGrid.B,IntGrid.Y,IntGrid.MP);

nextStates_small = [vec(nd_B) vec(nd_Y) vec(nd_MP)];

nStates_small = size(nextStates_small,1);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Boundaries for capital quality
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
eps_min = norminv(1e-5)*p.sigma_Y_i;
eps_max = norminv(1-1e-5)*p.sigma_Y_i;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Boundaries for liquidity
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
Y_i_min = (1-p.rho_Y_i)*p.mu_Y_i + p.rho_Y_i*min(Grid.Y_i) + eps_min;
Y_i_max = (1-p.rho_Y_i)*p.mu_Y_i + p.rho_Y_i*max(Grid.Y_i) + eps_max;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% preallocate default threshold
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

Y_i_threshold = zeros(nStates_small,1);

for ii = 1:nStates_small

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Function Handle
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    
    handle = @(Y_i) VF_Int([repmat(nextStates_small(ii,Grid.Size.all(1) > 1),length(Y_i),1) ...
        Y_i repmat(nextStates_small(ii,Grid.Size.all(3:end) > 1),length(Y_i),1)]);

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Default Thresholds
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%        
    
    vf_low = handle(Y_i_min);
    vf_high = handle(Y_i_max);   
    
    if vf_high >= 0 && vf_low >= 0
        % never default
        Y_i_threshold(ii) = Y_i_min;
    elseif vf_high < 0 && vf_low < 0
        % always default
        Y_i_threshold(ii) = Y_i_max;
    else
        % intermediate default threshold
                           
        % find a good starting point on a grid
        Y_i_grid = linspace(Y_i_min,Y_i_max,100)';
        
        f_grid = handle(Y_i_grid);
        
        [~,zero_pos] = min(abs(f_grid));
                                   
        Y_i_threshold(ii) = fzero(handle,Y_i_grid(zero_pos));
    end
end

Y_i_lagged = nextStates_bop(:,2);

nd_Y_i_threshold = reshape(Y_i_threshold,IntGrid.Size.B,1,IntGrid.Size.Y,IntGrid.Size.MP);

nd_Y_i_threshold_full = repmat(nd_Y_i_threshold,1,IntGrid.Size.Y_i,1,1);

eps_threshold = nd_Y_i_threshold_full(:) - (1-p.rho_Y_i)*p.mu_Y_i - p.rho_Y_i*Y_i_lagged;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%conditional cdf of the normalized shocks
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
cdf_eps_threshold = normcdf((eps_threshold)./p.sigma_Y_i);
cdf_eps_min = normcdf((eps_min)./p.sigma_Y_i);
cdf_eps_max = normcdf((eps_max)./p.sigma_Y_i);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% truncate
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
cdf_eps_threshold(cdf_eps_threshold < cdf_eps_min) = cdf_eps_min;
cdf_eps_threshold(cdf_eps_threshold > cdf_eps_max) = cdf_eps_max;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% interpolate on the full grid
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
nd_cdf_eps_threshold = reshape(cdf_eps_threshold,IntGrid.Size.all);
cdf_eps_threshold_int = griddedInterpolant(IntGrid.cell(IntGrid.Size.all > 1),squeeze(nd_cdf_eps_threshold),'makima','nearest');

