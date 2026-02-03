function [Y_1,L_1,L_bar_1,w_1] = output_function(p,z,R)

w_1 = exp(z)./(p.omega_EM*R^(1-p.theta) + 1 - p.omega_EM).^(1/(1-p.theta));
L_1  = (w_1*(p.theta-1)./p.theta/p.gamma).^(1/p.phi);
L_bar_1 = (p.omega_EM*R^(-p.theta) + 1 - p.omega_EM).^(-1).*(w_1./exp(z)).^p.theta.*L_1;
Y_1 = exp(z).*L_bar_1;