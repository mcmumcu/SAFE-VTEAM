%% SAFE-VTEAM example 1: reference profile of the paper
% Reproduces Section 3.3 of the paper with the default options:
%   common window 1.16-1.32 V, operating voltage 1.28 V, T_op = 6.5076 ns.
% 257 joint corners x 31 voltages x 3 gates; the run takes tens of minutes,
% less with the Parallel Computing Toolbox.

here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..'));

res = safe_vteam([], 'OutDir', fullfile(here, 'out'), 'Name', 'reference');

fprintf('\nWindow %.2f-%.2f V, V = %.2f V, T_op = %.4f ns\n', ...
        res.common.window, res.common.V, res.common.Top*1e9);
for i = 1:numel(res.gate)
    fprintf('  %-5s window %.2f-%.2f V, limiting corner: %s\n', res.gate(i).name, ...
            res.gate(i).window, res.gate(i).limitingCorner);
end
