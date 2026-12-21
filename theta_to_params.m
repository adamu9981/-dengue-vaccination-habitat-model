function p = theta_to_params(th)
%THETA_TO_PARAMS Parameter struct from the fitted vector
% th = [tc knb K Mamp rho oR eh0 id0 sh0].
p = dengue_params();
p.tc = th(1); p.K = th(3); p.Mamp = th(4); p.rho = th(5); p.oR = th(6); p.eps = 0;
end
