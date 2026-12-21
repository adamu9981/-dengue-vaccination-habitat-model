function cmap = rdbu_map(n, lo, mid, hi)
%RDBU_MAP Diverging blue-white-red colormap with white at value MID on [LO, HI].
if nargin < 1, n = 256; end
if nargin < 2, lo = -1; mid = 0; hi = 1; end
blue = [0.02 0.19 0.38]; white = [0.97 0.97 0.97]; red = [0.40 0.00 0.12];
nb = max(2, round(n*(mid-lo)/(hi-lo)));  nr = max(2, n - nb);
cmap = [interp1([0 1], [blue; white], linspace(0,1,nb)); ...
        interp1([0 1], [white; red],  linspace(0,1,nr))];
end
