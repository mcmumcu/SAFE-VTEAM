%% SAFE-VTEAM quick check (about a minute)
% Runs the tool only at the limiting joint corner of the paper and at
% 1.28 V. The converged pulse must equal the paper value T_op = 6.5076 ns
% (converged NOT crossing 6507.5749 ps, NOR2 6498.2428 ps, NOR3 6489.1033 ps).

here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..'));

% limiting corner: ON side x0.85 / x1.15, OFF side x0.70 / x1.30
d = struct('Ron', 1e3*1.15,   'Roff', 300e3*0.70, ...
           'von', 1.5*0.85,   'voff', -0.3*1.30, ...
           'kon', -216.2*0.85,'koff', 0.091*0.70, ...
           'alphaon', 4*0.85, 'alphaoff', 4*0.70);

res = safe_vteam(d, 'TolOn',0, 'TolOff',0, 'Family',false, 'Voltages',1.28, ...
                 'Plot',false, 'OutDir',fullfile(here,'out'), 'Name','quick_check');

ok = abs(res.common.Top - 6.5076e-9) < 1e-15;
fprintf('\nT_op = %.4f ns (paper 6.5076 ns): %s\n', res.common.Top*1e9, ...
        char(ok*'PASS' + ~ok*'FAIL'));
