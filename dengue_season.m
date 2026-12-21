function M = dengue_season(t, p)
%DENGUE_SEASON One-year-periodic asymmetric Gaussian pulse, M(t) >= 0.
d = mod(t - p.tc + p.per/2, p.per) - p.per/2;
w = p.wp * ones(size(d));
w(d < 0) = p.wm;
M = p.Mamp * exp(-(d ./ w).^2);
end
