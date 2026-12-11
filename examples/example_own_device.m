%% SAFE-VTEAM example 2: your own VTEAM parameter set
% 1) Enter the VTEAM parameters of your device (fields you leave out take
%    the reference value of the paper).
% 2) Set the tolerances you want to cover and a voltage grid.
% 3) Run a quick nominal check first, then the full joint-corner analysis.

here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..'));

% ---- 1. device (polarity as in the paper: von > 0, voff < 0, kon < 0) ----
dev.Ron      = 1e3;      % ohm
dev.Roff     = 300e3;    % ohm
dev.von      = 1.5;      % V
dev.voff     = -0.3;     % V
dev.kon      = -216.2;   % m/s
dev.koff     = 0.091;    % m/s
dev.alphaon  = 4;
dev.alphaoff = 4;
dev.woff     = 3e-9;     % m
dev.pwin     = 10;       % window exponent

% ---- 2. tolerances and voltage grid ----
tolOn  = 0.15;               % Ron, von, kon, alphaon
tolOff = 0.30;               % Roff, voff, koff, alphaoff
V      = 0.80:0.02:1.80;     % wide grid for a first run

% ---- 3a. quick nominal check (2 corners, about a minute) ----
nom = safe_vteam(dev, 'TolOn', 0, 'TolOff', 0, 'Voltages', V, ...
                 'Converge', false, 'Plot', false, 'Family', false, ...
                 'OutDir', fullfile(here,'out'), 'Name', 'own_nominal');
if any(isnan(nom.common.window))
    error('No nominal window on this grid: widen V or the ''Budget'' option.');
end
fprintf('Nominal window: %.2f-%.2f V\n', nom.common.window);

% ---- 3b. full joint-corner analysis around the nominal window ----
res = safe_vteam(dev, 'TolOn', tolOn, 'TolOff', tolOff, 'Voltages', V, ...
                 'OutDir', fullfile(here,'out'), 'Name', 'own_device');
if ~any(isnan(res.common.window))
    fprintf('Safe window %.2f-%.2f V -> use V = %.2f V for T_op = %.4f ns\n', ...
            res.common.window, res.common.V, res.common.Top*1e9);
end

% Per-parameter multipliers instead of TolOn/TolOff, e.g. a tighter Ron:
%   safe_vteam(dev, 'Tolerances', struct('Ron',[0.95 1.05]), 'Voltages', V);
