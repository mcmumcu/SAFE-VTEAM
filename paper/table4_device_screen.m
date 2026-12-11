function T = table4_device_screen(Tmax)
%TABLE4_DEVICE_SCREEN  Initial-divider screen of published VTEAM profiles
%(Table 4 of the article).
%
%   T = table4_device_screen        % T_max = 10 ns, as in the article
%   T = table4_device_screen(Tmax)
%
%   For a large resistance ratio, an operand in a hold pattern sees nearly
%   V0, and the output device in the limiting switching pattern sees about
%   V0/2. With the operand condition V0 < V_ON and the initial switching
%   rate of the output, a profile can complete the output transition within
%   T_max only if
%
%       (V0/(2|V_OFF|) - 1)^alpha_OFF * |k_OFF|/(w_OFF - w_ON) >= 1/T_max
%
%   for V0 > 2|V_OFF|, evaluated at V0 = V_ON. A profile with
%   V_ON/(2|V_OFF|) <= 1 is excluded by the threshold ratio; a profile that
%   passes the threshold ratio but not the rate condition is excluded by
%   the rate. The screen is a heuristic: it neglects the evolving divider
%   and the window function and is neither necessary nor sufficient for a
%   dynamic operating window.
%
%   Parameter sources
%     Kvatinsky et al., IEEE Trans. Circuits Syst. II 62(8), 786-790 (2015),
%       Table I (Pt-Hf-Ti, ferroelectric, metallic nanowire) and Table II
%       (VTEAM fits to the Yakopcic, BCM and TEAM models).
%     Wang and Wu, Proc. PEAI 2024, pp. 515-518, Table 1 (SiOx, PSO fit).
%   The sources write the SET threshold as negative and the RESET threshold
%   as positive; here von > 0 drives the device to Ron and voff < 0 drives
%   it to Roff, so the two thresholds are entered with exchanged signs. The
%   screen uses only their magnitudes.
%
%   The table is printed and written to table4_device_screen.csv.

if nargin < 1, Tmax = 10e-9; end

%   name                 Ron     Roff     von     voff     aoff  koff      won  woff     i-v
P = {
    'This work',          1e3,    300e3,   1.5,    -0.3,    4,    0.091,    0,   3e-9,    'linear'
    'Pt-Hf-Ti',           100,    2.5e3,   0.53,   -0.5,    1,    4.03e-8,  0,   10e-9,   'linear'
    'Ferroelectric',      1.5e5,  5e7,     5.7,    -1.4,    5,    1e-4,     0,   10e-9,   'linear'
    'Metallic nanowire',  17.3,   34,      0.09,   -0.145,  3,    5e-4,     0,   10e-9,   'exponential'
    'Yakopcic fit',       387,    1069.5,  0.15,   -0.16,   3,    2.49e-6,  0,   10e-9,   'linear'
    'BCM fit',            1e3,    1e4,     3.5,    -0.15,   1,    5.46e-10, 0,   10e-9,   'linear'
    'TEAM fit',           50,     1e3,     0.2,    -0.02,   1,    5e-4,     0,   3e-9,    'linear'
    'SiOx PSO',           300,    18e3,    0.6678, -0.8695, 3,    NaN,      NaN, NaN,     'exponential'
    };
% For the SiOx profile the source gives k_OFF and the state bounds in units
% that are not needed here: the profile is excluded by the threshold ratio
% before the rate is evaluated.

n = size(P,1);
name   = P(:,1);
ratio  = zeros(n,1);
thr    = zeros(n,1);
rate   = nan(n,1);
screen = cell(n,1);
iv     = P(:,10);
need   = 1/Tmax;

for i = 1:n
    [Ron, Roff, von, voff, aoff, koff, won, woff] = P{i,2:9};
    ratio(i) = Roff/Ron;
    thr(i)   = von/(2*abs(voff));
    if thr(i) <= 1
        screen{i} = 'threshold';
        continue
    end
    rate(i) = (thr(i) - 1)^aoff * abs(koff)/(woff - won);
    if rate(i) >= need
        screen{i} = 'pass';
    else
        screen{i} = 'rate';
    end
end

T = table(name, ratio, thr, rate, iv, screen, 'VariableNames', ...
    {'Profile', 'Roff_over_Ron', 'Von_over_2Voff', 'RateMargin_per_s', 'IV', 'Screen'});

fprintf('\nInitial-divider screen, T_max = %g ns (required rate %.1e 1/s)\n', ...
    Tmax*1e9, need);
fprintf('%-20s %9s %10s %14s %-12s %s\n', 'Profile', 'Roff/Ron', ...
    'Von/2|Voff|', 'rate (1/s)', 'i-v', 'screen');
for i = 1:n
    if isnan(rate(i)), r = '---'; else, r = sprintf('%.2g', rate(i)); end
    fprintf('%-20s %9.3g %10.2f %14s %-12s %s\n', name{i}, ratio(i), ...
        thr(i), r, iv{i}, screen{i});
end

writetable(T, 'table4_device_screen.csv');
fprintf('written table4_device_screen.csv\n');
end
