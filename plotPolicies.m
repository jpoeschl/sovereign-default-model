function plotPolicies(p,Pols,Vals,Grid,IntGrid)

B_pol_2D = reshape(Pols.youngFirm.B,Grid.Size.B,Grid.Size.Y_i);
EV_pol_2D = reshape(Vals.youngFirm.EV,Grid.Size.B,Grid.Size.Y_i);
Q_pol_2D = reshape(Vals.youngFirm.Q(:,1),Grid.Size.B,Grid.Size.Y_i);

lowVal = find(Grid.Y_i/p.mu_Y_i > 0.95,1,'first');
highVal = find(Grid.Y_i/p.mu_Y_i < 1.05,1,'last');

figure
subplot(3,1,1)
plot(-IntGrid.B,EV_pol_2D(:,[lowVal highVal]))
legend('y_{low}','y_{high}')
title('Expected Value Function')

subplot(3,1,2)
plot(-IntGrid.B,Q_pol_2D(:,[lowVal highVal]))
legend('y_{low}','y_{high}')
title('Bond Price')

subplot(3,1,3)
plot(-Grid.B,-squeeze(B_pol_2D(:,[lowVal highVal])))
legend('y_{low}','y_{high}')
title('Savings Policy Function')

% ylim([-0.15 0.1])
% xlim([-0.3 0.2])