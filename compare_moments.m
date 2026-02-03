function table_1 = compare_moments(TimeSeries)

% identify all default episodes
[idx_time,idx_country] = find(TimeSeries.default == 1);

idx_time = idx_time(idx_time > 77);
idx_country = idx_country(idx_time > 77);

n_defaults = min(length(idx_time),5000);

field_names = fieldnames(TimeSeries);

n_fields = length(field_names);

% for each default, get the preceding 74 observations
% default in 75th period
% get periods 1:74
% last exclusion in -1
for ff = 1:n_fields

    varVal = zeros(74,n_defaults);
    idx_exclusion = zeros(1,n_defaults);

    for dd = 1:n_defaults
        
        one_period_prior = idx_time(dd) - 74;
        first_period = idx_time(dd) - 74;
        last_period = idx_time(dd) - 1;
        
        if TimeSeries.isExcluded(one_period_prior:last_period,idx_country(dd)) == 0
            
            idx_exclusion(dd) = 0;

        else

            idx_exclusion(dd) = 1;

        end

        eval(sprintf("varVal(:,dd) = TimeSeries.%s(first_period:last_period,idx_country(dd));",field_names{ff}));
        
    end

    sum(idx_exclusion);

    eval(sprintf("TS_Sample.%s=varVal(:,idx_exclusion == 0);",field_names{ff}))
end

positive_debt = TS_Sample.b_hat_prime(:) > 1e-1;

ModelStats(1) = 100*std(log(TS_Sample.output(:)));
ModelStats(2) = 100*std(log(TS_Sample.C(:)));
ModelStats(3) = 100*std(TS_Sample.trade_balance(positive_debt)./TS_Sample.output(positive_debt));
ModelStats(4) = 400*std(TS_Sample.spread(positive_debt),'omitnan');
ModelStats(5) = corr(TS_Sample.output(positive_debt),TS_Sample.C(positive_debt));
ModelStats(6) = corr(TS_Sample.output(positive_debt),TS_Sample.trade_balance(positive_debt));
ModelStats(7) = corr(log(TS_Sample.output(positive_debt & ~isnan(TS_Sample.spread(:)))),TS_Sample.spread(positive_debt & ~isnan(TS_Sample.spread(:))));
ModelStats(8) = corr(TS_Sample.trade_balance(positive_debt & ~isnan(TS_Sample.spread(:))),TS_Sample.spread(positive_debt & ~isnan(TS_Sample.spread(:))));
ModelStats(9) = 400*mean(TS_Sample.spread(positive_debt),'omitnan');
ModelStats(10) = 10000*mean(TimeSeries.default(:),'omitnan');
ModelStats(11) = mean(100*TS_Sample.b_hat_prime(positive_debt)./(TS_Sample.output(positive_debt)),'omitnan');

ArellanoStats = [5.81 6.31 1.38 6.20 0.97 -0.23 -0.20 0.41 3.78 77 5];

HatchondoStats = [5.63 6 1.08 2.7 0.98 -0.23 -0.48 0.83 3.34 74 4];

JangLeeStats = [nan nan 0.97 4*0.48 nan nan -0.41 0.71 4*0.62 1004/50 3.22];

StatNames = {'Std. Y','Std. C','Std. TB/Y','Std. R_s','Corr(C,Y)','Corr(TB/Y,Y)','Corr(R_s,Y)','Corr(R_S,TB/Y)','E(R_S)','Defaults per 10,000 quarters','Mean debt output ratio (%)'};

table_1 = table(ModelStats',ArellanoStats',HatchondoStats',JangLeeStats','RowNames',StatNames,'VariableNames',{'Me','Arellano','Hatchondo et al.','Jang & Lee'});