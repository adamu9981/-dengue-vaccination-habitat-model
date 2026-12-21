function [r, pval, rx, ry] = prcc_calc(X, y)
%PRCC_CALC Partial rank correlation coefficients of each column of X with y.
% Also returns the rank residuals (rx, ry) used for the scatter plots.
[n, k] = size(X);
R  = zeros(n, k);  for j = 1:k, R(:,j) = tiedrank(X(:,j)); end
Ry = tiedrank(y(:));
r = zeros(1,k); pval = zeros(1,k); rx = zeros(n,k); ry = zeros(n,k);
for j = 1:k
    A = [ones(n,1), R(:, [1:j-1, j+1:k])];
    rx(:,j) = R(:,j) - A*(A\R(:,j));
    ry(:,j) = Ry     - A*(A\Ry);
    c = corrcoef(rx(:,j), ry(:,j));  r(j) = c(1,2);
    df = n - 2 - (k - 1);
    t  = r(j)*sqrt(df/(1 - r(j)^2));
    pval(j) = 2*tcdf(-abs(t), df);
end
end
