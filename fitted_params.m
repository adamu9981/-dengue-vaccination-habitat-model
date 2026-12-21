function [p, th, x0] = fitted_params()
%FITTED_PARAMS Fitted parameters: from fit_revised_result.mat if present,
% otherwise the published estimates (penalised fit, HR11 2024, 51 weeks).
th = [19.170485 45.885522 0.059371437 4.7250394 0.0014515001 ...
      8.3531655e-06 0.00086438141 0.014336494 0.0020322297];
if isfile('fit_revised_result.mat')
    S = load('fit_revised_result.mat', 'thHat');  th = S.thHat(:)';
end
p  = theta_to_params(th);
x0 = dengue_initial(p, th(9), th(7), th(8));
end
