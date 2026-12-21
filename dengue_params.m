function p = dengue_params()
%DENGUE_PARAMS Baseline parameters (weekly time scale) for the revised model.
%   Values follow Table 2 of the submitted manuscript except where noted.
p.muh  = 0.0002512;   % natural human mortality = recruitment
p.g    = 1.1864;      % gamma, E_H -> infectious
p.xi   = 0.55;        % proportion entering I_HA
p.th   = 1.0938;      % theta, exit rate from I_HA
p.nu   = 0.328833;    % proportion of I_HA recovering directly
p.psi  = 1.4;         % CHANGED: fixed exit rate from I_HS (mean 5 days); was fitted, hit bound 2
p.sig  = 0.055;       % proportion of symptomatic cases hospitalised
p.phi  = 1.638;       % recovery rate from H
p.rho  = 0.00127;     % waning of cross-protection, R -> S_W (refit)
p.oR   = 0.504;       % residual protection in S_W (refit; was "omega")
p.oV   = 0.64;        % NEW: vaccine efficacy in seropositives (trial-based; verify source)
p.eps  = 0;           % vaccination rate (scenario)
p.phD  = 2.87;        % biting rate
p.bH   = 0.375;  p.bD = 0.375;
p.tau  = 21.12362;  p.al = 0.56392;  p.muA = 1.41218;  p.muD = 0.21;
p.K    = 0.961;       % baseline per-host aquatic carrying capacity K0 (refit)
p.Mamp = 1.0;         % seasonal amplitude on K (NOW ESTIMATED)
p.tc   = 24.8;        % peak week of K(t) (refit)
p.wm   = 8;  p.wp = 12;   % widths of the seasonal pulse before/after tc
p.per  = 52;          % period (weeks)
p.NH   = 4480450;
p.prep = 0.132;       % reporting probability (fixed)
end
