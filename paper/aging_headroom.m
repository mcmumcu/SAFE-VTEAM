%% =======================================================================
%  aging_headroom.m
%  SAFE-VTEAM: AGING HEADROOM
%
%  Question: the operating point (V = 1.28 V, T_op = 6.5076 ns; exact
%  initialization SET +3.0 V / 0.1148 ns, RESET -2.5 V / 0.7172 ns) is
%  verified over the +-15/+-30 % joint-corner box. What does ADDITIONAL,
%  systematic, endurance-type parameter drift beyond that box cost?
%  VTEAM has no wear-out physics, so aging is represented phenomenologically
%  as a common drift of the device parameters applied on top of every
%  corner; no drift rate (drift per cycle) is assumed.
%
%  Every joint corner is aged multiplicatively along a drift direction:
%      theta_aged = theta_corner * (1 + dir_theta * d),   d >= 0
%  and the largest d for which the point still passes is the headroom.
%
%  Drift directions (cfg.modes):
%    Roff_down   : Roff (1-d)                       HRS degradation
%    Ron_up      : Ron  (1+d)                       LRS degradation
%    window      : Roff (1-d), Ron (1+d)            window closure
%    vth_down    : von (1-d), voff (1-d)            thresholds shrink
%    vth_up      : von (1+d), voff (1+d)            thresholds grow
%    slow        : kon (1-d), koff (1-d)            slower kinetics
%    combined    : window + slow
%
%  Stage 1  GATE level (NOT/NOR2/NOR3, all 2^N patterns, 257 corners):
%           bisection on d for the cfg.Kgate most critical corners, then a
%           full 257-corner check at d*; corners failing there are added
%           and bisected (repeat until consistent).
%  Stage 2  FULL ADDER (Talati schedule, 8 vectors): bisection on d for the
%           cfg.Kfa corners with the smallest FA margin at d = 0, plus the
%           gate-level limiting corner of the same mode. FA headroom is
%           reported as the minimum over these corners (upper bound on the
%           true FA headroom; optional full check with cfg.faVerifyAll).
%
%  Logic bands track each (aged) device's own Ron/Roff, as in the paper
%  (self-referenced sensing). The ON/OFF ratio at the headroom is printed
%  so that a fixed-reference interpretation can be made as well.
%% =======================================================================
%  ANALYSIS MODES (cfg.analysis)
%   'requiredPulse' (default): for every drift mode and drift level d, the
%       pulse the gates REQUIRE at cfg.V, i.e. the longest switching time
%       over all 257 aged corners and all patterns, T_req(d), and whether
%       the operands survive that pulse. Reported as T_req(d)/T_req(0).
%       This is the useful form when the design pulse is T_op itself:
%       T_op has zero margin at its limiting corners by construction, so a
%       pass/fail headroom at T_op would be zero for every drift that slows
%       switching. T_req(d) tells instead how much pulse a given drift costs.
%       The same is reported for the two initialization pulses (exact
%       criterion: residual 0.01 ohm from the rail, series topology,
%       quadrature as in fig_write_window_summary_fig5.m), since they also
%       sit at zero margin at their slowest corner.
%       Gate times use the base Euler resolution (no Richardson step); the
%       discretization error (~0.1 ps) cancels in the ratio T_req(d)/T_req(0).
%       It also reports the LONGEST pulse that the logic-0 operands of the
%       all-zero case tolerate (T_dist): in that case the output does not
%       switch, so the operands carry almost the full amplitude for the whole
%       pulse, and a drift that lowers V_ON, or a longer (guard-banded) pulse,
%       can push them out of the retention band. At the end, the drift that a
%       pulse guard band g covers is listed for each pulse and for T_dist.
%   'headroom': the original pass/fail headroom at the fixed pulse cfg.T
%       (stage 1 gates, stage 2 full adder). Meaningful only if cfg.T
%       carries a margin above T_op.
%% =======================================================================
clear; clc;

cfg.analysis = 'requiredPulse';   % 'requiredPulse' | 'headroom'
cfg.dgrid    = [0 0.05 0.10 0.15 0.20 0.30 0.40 0.50];
cfg.V        = 1.28;
cfg.T        = 6.5076e-9;         % T_op, converged (replace with the gate-run T_op)
cfg.modes    = {'Roff_down','Ron_up','window','vth_down','vth_up','slow','combined'};
cfg.dmax     = 0.90;
cfg.dtol     = 0.005;             % bisection resolution on d (0.5 %)
cfg.Kgate    = 16;
cfg.Kfa      = 12;
cfg.runFA    = true;
cfg.faVerifyAll = false;          % true: full 257x8 FA check at the FA headroom (~15 min/mode)
cfg.fanins   = [1 2 3];
cfg.useParallel = true;
cfg.guard    = [0 0.10 0.25];     % guard bands evaluated at the end (fraction of the pulse)
cfg.outDir = fileparts(mfilename('fullpath')); if isempty(cfg.outDir), cfg.outDir = pwd; end

p0.Ron = 1e3;   p0.Roff = 300e3;  p0.von = 1.5;  p0.voff = -0.3;
p0.alphaon = 4; p0.alphaoff = 4;  p0.kon = -216.2; p0.koff = 0.091;
p0.won = 0;     p0.woff = 3e-9;   p0.pwin = 10;   p0.deltav = 0.1;

sw.Ron_on = 2;  sw.nSwitch = 2;  sw.Rseries = 4;
num.dt_max = 0.5e-12; num.dt_min = 1e-16; num.slewFrac = 0.01; num.tauFrac = 0.05;
num.bandFrac = 1e-3;  num.holdFrac = 1e-2;  num.marginTol = 1e-8;   % fractions of the endpoint
num.budget = cfg.T;               % gate runs stop at T (pass/fail only)
prog.Vset = 3.0;  prog.Tset = 0.1148e-9;   % exact initialization (fixed, not re-derived)
prog.Vreset = -2.5;  prog.Treset = 0.7172e-9;
prog.deltaInit = 0.01;                     % ohm, exact-initialization residual

PNAME = {'Ron','Roff','von','voff','kon','koff','alphaon','alphaoff'};
JOINT = [0.85 1.15; 0.70 1.30; 0.85 1.15; 0.70 1.30; ...
         0.85 1.15; 0.70 1.30; 0.85 1.15; 0.70 1.30];
SCH = talatiSchedule();
VEC = dec2bin(0:7) - '0';
PC  = jointCorners(p0, PNAME, JOINT);  nC = numel(PC);
PATS = cell(1,3);  for N = 1:3, PATS{N} = allPatterns(N); end

if cfg.useParallel, try, if isempty(gcp('nocreate')), parpool; end, catch, end, end
tAll = tic;

%% ---- REQUIRED-PULSE ANALYSIS -------------------------------------------
if strcmpi(cfg.analysis, 'requiredPulse')
    numR = num;  numR.budget = 30e-9;      % generous ceiling for aged corners
    nd = numel(cfg.dgrid);  nm = numel(cfg.modes);
    RP.modes = cfg.modes;  RP.d = cfg.dgrid;
    RP.Treq = nan(nm, nd);  RP.ok = false(nm, nd);  RP.corner = zeros(nm, nd);
    RP.Tset = nan(nm, nd);  RP.Treset = nan(nm, nd);  RP.nBad = zeros(nm, nd);
    RP.Tdist = inf(nm, nd);
    for im = 1:nm
        dirv = driftDir(cfg.modes{im}, PNAME);
        for k = 1:nd
            d = cfg.dgrid(k);
            tc = nan(nC,1);  ts = nan(nC,1);  tr = nan(nC,1);  td = inf(nC,1);
            parfor c = 1:nC
                P = ageP(PC{c}, PNAME, dirv, d);  t = 0;
                for N = cfg.fanins
                    tt = reqTime(N, P, sw, numR, cfg.V, PATS{N});
                    if isnan(tt), t = nan; break; end
                    t = max(t, tt);
                end
                tc(c) = t;
                p1 = devParams(P, 1);
                ts(c) = presetTime(p1, prog.Vset,   sw.Rseries, prog.deltaInit, true);
                tr(c) = presetTime(p1, prog.Vreset, sw.Rseries, prog.deltaInit, false);
                for N = cfg.fanins
                    td(c) = min(td(c), holdTime(p1, N, cfg.V, sw.Rseries, num.holdFrac));
                end
            end
            RP.Tdist(im,k) = min(td);
            RP.nBad(im,k) = sum(isnan(tc));
            if any(isnan(tc))
                RP.ok(im,k) = false;  RP.Treq(im,k) = nan;
            else
                [RP.Treq(im,k), RP.corner(im,k)] = max(tc);  RP.ok(im,k) = true;
            end
            if ~any(isnan(ts)), RP.Tset(im,k)   = max(ts); end
            if ~any(isnan(tr)), RP.Treset(im,k) = max(tr); end
        end
        T0 = RP.Treq(im,1);
        fprintf('\n%-10s (%s)\n', cfg.modes{im}, meaning(cfg.modes{im}));
        fprintf('   %6s  %-36s  %-20s  %-20s  %s\n', 'd', 'compute pulse at V', ...
                'SET +3.0 V preset', 'RESET -2.5 V preset', 'hold-case limit');
        for k = 1:nd
            if RP.ok(im,k)
                sg = sprintf('%8.4f ns (%+6.2f %%) c%-3d', 1e9*RP.Treq(im,k), ...
                     100*(RP.Treq(im,k)/T0-1), RP.corner(im,k));
            else
                sg = sprintf('no valid pulse (%d corners)', RP.nBad(im,k));
            end
            if isinf(RP.Tdist(im,k)), sd = 'none';
            elseif RP.Tdist(im,k) > 1e-6, sd = '> 1 us';
            else, sd = sprintf('%.4f ns', 1e9*RP.Tdist(im,k)); end
            fprintf('   %4.0f %%  %-36s  %-20s  %-20s  %s\n', 100*cfg.dgrid(k), sg, ...
                    fmtT(RP.Tset(im,k), RP.Tset(im,1)), fmtT(RP.Treset(im,k), RP.Treset(im,1)), sd);
        end
    end
    fprintf('\n(reference: T_op = %.4f ns, SET %.4f ns, RESET %.4f ns; a %%-value is the\n', ...
            1e9*cfg.T, 1e9*prog.Tset, 1e9*prog.Treset);
    fprintf(' guard band that pulse needs to stay valid after that drift; hold-case limit =\n');
    fprintf(' longest pulse the logic-0 operands of the all-zero case tolerate)\n');

    % ---- drift covered by a pulse guard band g -------------------------
    % compute/SET/RESET: linear interpolation of the guard-band curve on the
    % d grid (conservative where the curve is convex); hold case: bisection
    % on d for the longest guarded compute pulse cfg.T*(1+g).
    fprintf('\nDrift covered by a guard band g on every pulse\n');
    fprintf('   %-10s %5s   %-9s %-9s %-9s %-9s\n', 'mode', 'g', 'compute', 'SET', 'RESET', 'hold case');
    RP.guard = cfg.guard;  RP.cover = nan(nm, numel(cfg.guard), 4);
    for im = 1:nm
        dirv = driftDir(cfg.modes{im}, PNAME);
        for ig = 1:numel(cfg.guard)
            g = cfg.guard(ig);  Tg = cfg.T*(1 + g);
            cv = [coveredD(RP.d, RP.Treq(im,:)/RP.Treq(im,1) - 1, g), ...
                  coveredD(RP.d, RP.Tset(im,:)/RP.Tset(im,1) - 1, g), ...
                  coveredD(RP.d, RP.Treset(im,:)/RP.Treset(im,1) - 1, g), inf];
            kf = find(RP.Tdist(im,:) < Tg, 1);
            if ~isempty(kf)
                f = @(dd) holdLimit(PC, PNAME, dirv, dd, cfg.fanins, cfg.V, sw.Rseries, num.holdFrac) >= Tg;
                cv(4) = bisectD(f, RP.d(kf), 1e-5);
            end
            RP.cover(im, ig, :) = cv;
            fprintf('   %-10s %4.0f%%   %-9s %-9s %-9s %-9s\n', cfg.modes{im}, 100*g, ...
                    fmtD(cv(1), max(RP.d)), fmtD(cv(2), max(RP.d)), fmtD(cv(3), max(RP.d)), fmtD(cv(4), max(RP.d)));
        end
    end
    save(fullfile(cfg.outDir,'aging_required_pulse.mat'),'RP','cfg','-v7');
    fprintf('\ndone in %.1f min\n', toc(tAll)/60);
    return
end

%% ---- d = 0 reference: gate margins per corner ----------------------------
gm0 = zeros(nC,1);
parfor c = 1:nC
    gm0(c) = gateCornerMargin(PC{c}, cfg.fanins, PATS, sw, num, cfg.V, cfg.T);
end
fprintf('gate level, d = 0: all corners pass = %d, min margin %.4f\n', all(gm0 >= 0), min(gm0));
[~, ordG] = sort(gm0);

%% ---- d = 0 reference: FA margins per corner -------------------------------
if cfg.runFA
    fm0 = inf(nC,1);
    parfor c = 1:nC
        m = inf;
        for v = 1:8
            rr = runFA(VEC(v,:), PC{c}, sw, num, prog, cfg.V, cfg.T, SCH, true);
            m = min(m, min(rr.minW, rr.minR));  if ~rr.ok, m = -1; end
        end
        fm0(c) = m;
    end
    fprintf('FA level,   d = 0: all corners pass = %d, min margin %.4f\n', all(fm0 >= 0), min(fm0));
    [~, ordF] = sort(fm0);
end

%% ---- per drift mode ---------------------------------------------------------
RES = struct([]);
for im = 1:numel(cfg.modes)
    mode = cfg.modes{im};
    dirv = driftDir(mode, PNAME);
    fprintf('\n=== mode %-9s (dir %s) ===\n', mode, mat2str(dirv));

    % ---------- Stage 1: gate level ----------
    cand = ordG(1:min(cfg.Kgate,nC)).';
    dG = inf(nC,1);
    while true
        todo = cand(isinf(dG(cand)));
        dtmp = nan(numel(todo),1);
        parfor j = 1:numel(todo)
            c = todo(j);
            f = @(d) gateCornerMargin(ageP(PC{c}, PNAME, dirv, d), cfg.fanins, PATS, sw, num, cfg.V, cfg.T) >= 0;
            dtmp(j) = bisectD(f, cfg.dmax, cfg.dtol);
        end
        dG(todo) = dtmp;
        dStar = min(dG(cand));
        dChk = max(0, min(dStar, cfg.dmax));
        % full check at d*
        okAll = true(nC,1);
        parfor c = 1:nC
            okAll(c) = gateCornerMargin(ageP(PC{c}, PNAME, dirv, dChk), cfg.fanins, PATS, sw, num, cfg.V, cfg.T) >= 0;
        end
        newBad = setdiff(find(~okAll).', cand);
        if isempty(newBad), break; end
        fprintf('  gate: %d additional corners fail at d = %.3f, adding them\n', numel(newBad), dStar);
        cand = [cand newBad]; %#ok<AGROW>
    end
    [~, k] = min(dG);  cG = k;
    Pg = ageP(PC{cG}, PNAME, dirv, dChk);
    fprintf('  GATE headroom d* = %s   limiting corner %d: %s\n', fmtD(dStar, cfg.dmax), cG, cornerLabel(PNAME, JOINT, cG));
    fprintf('       at d*: Ron = %.0f ohm, Roff = %.0f ohm, Roff/Ron = %.1f, von = %.3f V, voff = %.3f V\n', ...
        Pg.Ron(1), Pg.Roff(1), Pg.Roff(1)/Pg.Ron(1), Pg.von(1), Pg.voff(1));
    [why, gname] = gateFailMech(ageP(PC{cG}, PNAME, dirv, min(cfg.dmax, dStar + cfg.dtol)), ...
                                cfg.fanins, PATS, sw, num, cfg.V, cfg.T);
    fprintf('       first failure just above d*: %s, %s\n', gname, why);

    st.mode = mode;  st.dir = dirv;  st.dGate = dStar;  st.cornerGate = cG;
    st.dGateAll = dG;  st.mechGate = why;  st.gateGate = gname;

    % ---------- Stage 2: full adder ----------
    if cfg.runFA
        candF = unique([ordF(1:min(cfg.Kfa,nC)).' cG], 'stable');
        dF = nan(numel(candF),1);
        dHi = min(cfg.dmax, dStar + 2*cfg.dtol);
        parfor j = 1:numel(candF)
            c = candF(j);
            f = @(d) faPass(ageP(PC{c}, PNAME, dirv, d), VEC, sw, num, prog, cfg.V, cfg.T, SCH);
            dF(j) = bisectD(f, dHi, cfg.dtol);
        end
        [dFA, k] = min(dF);  cF = candF(k);
        fprintf('  FA   headroom d* <= %s   limiting corner %d: %s\n', fmtD(dFA, dHi), cF, cornerLabel(PNAME, JOINT, cF));
        [mech, cyc] = faFailMech(ageP(PC{cF}, PNAME, dirv, min(dHi, dFA + cfg.dtol)), VEC, sw, num, prog, cfg.V, cfg.T, SCH);
        fprintf('       first failure just above d*: %s (cycle %d)\n', mech, cyc);
        st.dFA = dFA;  st.dFAhi = dHi;  st.cornerFA = cF;  st.candFA = candF;  st.dFAcand = dF;  st.mechFA = mech;
        if cfg.faVerifyAll
            okF = true(nC,1);
            parfor c = 1:nC
                okF(c) = faPass(ageP(PC{c}, PNAME, dirv, max(0,min(dFA,dHi))), VEC, sw, num, prog, cfg.V, cfg.T, SCH);
            end
            fprintf('       full FA check at d* = %.3f: %d/%d corners pass\n', dFA, sum(okF), nC);
            st.faAllOK = all(okF);
        end
    end
    RES = [RES st]; %#ok<AGROW>
end

%% ---- summary ---------------------------------------------------------------
fprintf('\n================ AGING HEADROOM SUMMARY (V = %.2f V, T = %.2f ns) ================\n', cfg.V, 1e9*cfg.T);
fprintf('%-10s %12s %12s   %s\n', 'mode', 'gate d*', 'FA d*', 'meaning of d*');
for im = 1:numel(RES)
    s = RES(im);
    if cfg.runFA, fa = fmtD(s.dFA, s.dFAhi); else, fa = '-'; end
    fprintf('%-10s %12s %12s   %s\n', s.mode, fmtD(s.dGate, cfg.dmax), fa, meaning(s.mode));
end
save(fullfile(cfg.outDir, 'aging_headroom.mat'), 'RES', 'cfg', 'gm0', '-v7');
if cfg.runFA, save(fullfile(cfg.outDir, 'aging_headroom.mat'), 'fm0', '-append'); end
fprintf('done in %.1f min\n', toc(tAll)/60);


%% =======================================================================
%  AGING HELPERS
%% =======================================================================
function dirv = driftDir(mode, PNAME)
dirv = zeros(1, numel(PNAME));
ix = @(n) find(strcmp(PNAME, n));
switch mode
    case 'Roff_down', dirv(ix('Roff')) = -1;
    case 'Ron_up',    dirv(ix('Ron'))  = +1;
    case 'window',    dirv(ix('Roff')) = -1;  dirv(ix('Ron')) = +1;
    case 'vth_down',  dirv(ix('von'))  = -1;  dirv(ix('voff')) = -1;
    case 'vth_up',    dirv(ix('von'))  = +1;  dirv(ix('voff')) = +1;
    case 'slow',      dirv(ix('kon'))  = -1;  dirv(ix('koff')) = -1;
    case 'combined',  dirv(ix('Roff')) = -1;  dirv(ix('Ron')) = +1;
                      dirv(ix('kon'))  = -1;  dirv(ix('koff')) = -1;
    otherwise, error('unknown drift mode %s', mode);
end
end

function P = ageP(P, PNAME, dirv, d)
for j = 1:numel(PNAME)
    if dirv(j) ~= 0, P.(PNAME{j}) = P.(PNAME{j}) * (1 + dirv(j)*d); end
end
end

% largest d in [0, dmax] with f(d) true, assuming monotonic failure in d.
% Returns inf if f(dmax) is true (headroom beyond the search range) and
% -1 if f(0) is false.
function d = bisectD(f, dmax, tol)
if ~f(0), d = -1; return; end
if f(dmax), d = inf; return; end
lo = 0;  hi = dmax;
while hi - lo > tol
    mid = 0.5*(lo + hi);
    if f(mid), lo = mid; else, hi = mid; end
end
d = lo;
end

function s = fmtT(t, t0)
if isnan(t), s = 'not reached'; else, s = sprintf('%.4f ns (%+6.2f %%)', 1e9*t, 100*(t/t0-1)); end
end

% scalar parameter set of one device (columns of the per-device vectors)
function p = devParams(P, m)
p = P;  f = fieldnames(P);
for j = 1:numel(f)
    v = P.(f{j});  if numel(v) > 1, p.(f{j}) = v(m); end
end
end

% Exact initialization time: one device in series with Rs, autonomous 1-D
% state equation, t = int ds/|ds/dt| from the opposite rail to a residual
% of deltaR ohm, evaluated in u = ln(distance to the destination rail).
% Same quadrature as exact_time in fig_write_window_summary_fig5.m.
% NaN if the device voltage does not exceed the threshold over the path.
function t = presetTime(p, V, Rs, deltaR, isSet)
dEnd = deltaR/(p.Roff - p.Ron);
vmin = V*p.Ron/(p.Ron + Rs);                    % smallest |device voltage|
if isSet, ok = vmin > p.von; else, ok = vmin < p.voff; end
if ~ok, t = NaN; return; end
f = @(u) exp(u)./presetRate(exp(u), p, V, Rs, isSet);
ws = warning('off', 'all');                    % bound <= 1e-18 s, harmless
t = integral(f, log(dEnd), 0, 'RelTol',1e-12, 'AbsTol',1e-20);
warning(ws);
end

function r = presetRate(d, p, V, Rs, isSet)
dR = p.Roff - p.Ron;  w = p.woff - p.won;
if isSet, s = d; else, s = 1 - d; end
R  = p.Ron + dR*s;
vm = V*R./(R + Rs);
if isSet
    r = abs((1-(s-1).^(2*p.pwin)) .* p.kon .* (vm/p.von-1).^p.alphaon)/w;
    r(vm <= p.von) = 0;
else
    r = abs((1-s.^(2*p.pwin)) .* p.koff .* (vm/p.voff-1).^p.alphaoff)/w;
    r(vm >= p.voff) = 0;
end
end

% Longest pulse that the logic-0 operands of the all-zero NOR_N case (NOT
% for N = 1) tolerate before leaving the retention band. Inputs start at
% R_OFF and see v_in = V r_in/(Rs + r_in + R_ON); the output stays at R_ON
% because v_out (< 10 mV) is far below |V_OFF|. Exact quadrature in the
% normalized state s; inf if v_in falls below V_ON before the band edge.
function t = holdTime(p, N, V, Rs, holdFrac)
ws = warning('off', 'all');
dR = p.Roff - p.Ron;  w = p.woff - p.won;
sEdge = 1 - holdFrac*p.Roff/dR;
vin = @(s) V*((p.Ron + dR*s)/N) ./ (Rs + (p.Ron + dR*s)/N + p.Ron);
if vin(sEdge) <= p.von
    t = inf;
else
    rate = @(s) (1 - (s-1).^(2*p.pwin)) .* abs(p.kon) .* (vin(s)/p.von - 1).^p.alphaon / w;
    t = integral(@(s) 1./rate(s), sEdge, 1, 'RelTol', 1e-10, 'AbsTol', 1e-30);
end
warning(ws);
end

% shortest hold-case limit over all corners and fan-ins at drift level d
function t = holdLimit(PC, PNAME, dirv, d, fanins, V, Rs, holdFrac)
t = inf;
for c = 1:numel(PC)
    p1 = devParams(ageP(PC{c}, PNAME, dirv, d), 1);
    for N = fanins, t = min(t, holdTime(p1, N, V, Rs, holdFrac)); end
end
end

% largest drift on the grid path whose guard band stays <= g (linear
% interpolation; NaN entries count as failures)
function dc = coveredD(dg, gb, g)
dc = inf;
for k = 2:numel(dg)
    if isnan(gb(k)), dc = dg(k-1); return; end
    if gb(k) > g, dc = dg(k-1) + (g - gb(k-1))/(gb(k) - gb(k-1))*(dg(k) - dg(k-1)); return; end
end
end

function s = fmtD(d, dmax)
if isinf(d), s = sprintf('> %.0f %%', 100*dmax);
elseif d < 0, s = 'fails at 0';
else, s = sprintf('%.1f %%', 100*d); end
end

function s = meaning(mode)
switch mode
    case 'Roff_down', s = 'extra relative drop of Roff';
    case 'Ron_up',    s = 'extra relative rise of Ron';
    case 'window',    s = 'Roff drops and Ron rises by d each';
    case 'vth_down',  s = '|von| and |voff| shrink by d';
    case 'vth_up',    s = '|von| and |voff| grow by d';
    case 'slow',      s = '|kon| and |koff| drop by d';
    case 'combined',  s = 'window closure + slower kinetics, d each';
    otherwise, s = '';
end
end

%% =======================================================================
%  GATE-LEVEL CHECK  (all fan-ins, all 2^N patterns)
%  margin >= 0  <=>  every pattern of every gate passes; the value is the
%  smallest of: timing margin 1 - t_cross/T, operand-disturb margin, and
%  output-hold margin (each normalised; 1 = untouched, 0 = band edge).
%% =======================================================================
function m = gateCornerMargin(P, fanins, PATS, sw, num, V, T)
m = inf;
for N = fanins
    r = evalSample(N, P, sw, num, V, T, PATS{N});
    if ~r.ok, m = -1; return; end
    m = min([m, 1 - r.tReq/T, r.mRet, r.mHold]);
end
end

function [why, gname] = gateFailMech(P, fanins, PATS, sw, num, V, T)
why = 'none';  gname = '-';
M = {'output missed logic-0 band','operand left disturb band', ...
     'hold pattern lost logic-1 output','switch timeout'};
for N = fanins
    r = evalSample(N, P, sw, num, V, T, PATS{N});
    if ~r.ok, why = M{r.why}; gname = gateName(N); return; end
end
end

%% =======================================================================
%  FA-LEVEL CHECK
%% =======================================================================
function ok = faPass(P, VEC, sw, num, prog, V, T, SCH)
ok = true;
for v = 1:8
    rr = runFA(VEC(v,:), P, sw, num, prog, V, T, SCH, true);
    if ~rr.ok, ok = false; return; end
end
end

function [mech, cyc] = faFailMech(P, VEC, sw, num, prog, V, T, SCH)
mech = 'none';  cyc = 0;
for v = 1:8
    rr = runFA(VEC(v,:), P, sw, num, prog, V, T, SCH, true);
    if ~rr.ok
        if rr.failType == 1, t = 'write band missed'; else, t = 'retention band left'; end
        if rr.failCycle == 1, t = 'preset incomplete (cycle 1)'; end
        mech = sprintf('vector %d%d%d, %s %s M%d', VEC(v,:), t, rr.failGate, rr.failOut);
        cyc = rr.failCycle;  return
    end
end
end

%% =======================================================================
%  GATE SOLVER (identical to magic_gate_mismatch_mc.m)
%% =======================================================================
function r = evalSample(N, P, sw, num, V, T, pats)
crit = criteriaMM(P, num, N);
r.ok = true;  r.why = 0;  r.tReq = 0;  r.Eworst = 0;  r.Emean = 0;
r.mRet = inf;  r.mHold = inf;  r.Ipk = 0;
nP = size(pats,1);  tcr = nan(nP,1);  E = zeros(nP,1);
for ip = 1:nP
    pat = pats(ip,:);
    s = runGateMM(N, P, sw, num, V, pat, T, num.budget, crit);
    E(ip) = s.ET;  r.Ipk = max(r.Ipk, s.Ipk);
    r.mRet = min(r.mRet, s.mRet);
    if any(pat)
        tcr(ip) = s.tCross;
        if isnan(s.tCross)
            r.tReq = inf;  if r.ok, r.ok = false; r.why = 4; end
        else
            r.tReq = max(r.tReq, s.tCross);
            if s.RoutT < crit.R0min(end) && r.ok, r.ok = false; r.why = 1; end
        end
    else
        r.mHold = (crit.R1max(end) - s.RoutMaxT) / crit.bandW1(end);
        if r.mHold < 0 && r.ok, r.ok = false; r.why = 3; end
    end
    if s.mRet < 0 && r.ok, r.ok = false; r.why = 2; end
end
r.Eworst = max(E);  r.Emean = mean(E);
% spread of crossing time among permutations with the same number of ones
k = sum(pats,2);  sp = 0;
for kk = 1:N
    t = tcr(k==kk);  t = t(~isnan(t));
    if numel(t) > 1, sp = max(sp, (max(t)-min(t))/min(t)); end
end
r.permSpread = sp;
end

function t = reqTime(N, P, sw, num, V, pats)
crit = criteriaMM(P, num, N);  t = 0;
for ip = 1:size(pats,1)
    if ~any(pats(ip,:)), continue; end
    % snapshot at t = 0 (not used), stop at the crossing or at num.budget.
    % Operand disturb is judged at the crossing: once the output has left
    % the ON state the input voltage collapses, so it does not grow after it.
    s = runGateMM(N, P, sw, num, V, pats(ip,:), 0, num.budget, crit);
    if isnan(s.tCross) || s.mRetCross < 0, t = nan; return; end
    t = max(t, s.tCross);
end
end


%% =======================================================================
%  SOLVER WITH PER-DEVICE PARAMETERS
%  Devices 1..N = inputs (parallel), device N+1 = output (series).
%  The network is integrated up to Tstop; a snapshot is taken at tEval
%  (energy, output resistance, operand margins). tCross is recorded up to
%  Tstop so that a timing ratio can be reported even for failing samples.
%% =======================================================================

function s = runGateMM(N, P, sw, num, V, pattern, tEval, Tstop, crit)
won = P.won;  wspan = P.woff - P.won;
x = zeros(N,1);  r = zeros(N,1);  dx = zeros(N,1);
for i = 1:N
    if pattern(i) == 1, x(i) = won; else, x(i) = P.woff; end
end
xo = won;  Rsw = sw.nSwitch*sw.Ron_on;
Ron = P.Ron;  Rr = P.Roff - P.Ron;  von = P.von;
vonMin = min(von(1:N));
R0min = crit.R0min(N+1);

t = 0;  e = 0;  Ipk = 0;  tcr = nan;  snap = false;
ET = nan;  RoutT = nan;  RoutMaxT = nan;  mRetT = nan;  mRetCross = inf;
ro = Ron(N+1) + Rr(N+1)*min(max((xo-won)/wspan,0),1);
RoutMax = ro;  Rprev = ro;
tEnd = max(tEval, Tstop);

while true
    if ~snap && t >= tEval - 1e-24
        ET = e;  RoutT = ro;  RoutMaxT = RoutMax;
        mRetT = retMargin(x, pattern, P, crit, N);  snap = true;
        if ~isnan(tcr) || t >= tEnd, break; end
    end
    if t >= tEnd, break; end

    ginv = 0;
    for i = 1:N
        r(i) = Ron(i) + Rr(i)*min(max((x(i)-won)/wspan,0),1);
        ginv = ginv + 1/r(i);
    end
    rin = 1/ginv;
    ro  = Ron(N+1) + Rr(N+1)*min(max((xo-won)/wspan,0),1);
    I   = V/(Rsw + rin + ro);
    vin = I*rin;  vout = I*ro;

    slew = 0;
    if vin > vonMin
        for i = 1:N
            dx(i) = dxdtD(vin, x(i), P, i);
            if abs(dx(i)) > slew, slew = abs(dx(i)); end
        end
    else
        dx(:) = 0;
    end
    dxo = dxdtD(-vout, xo, P, N+1);  ado = abs(dxo);
    if ado > slew, slew = ado; end

    pw = abs(vout*I);  imax = abs(I);
    for i = 1:N
        ii = vin/r(i);  pw = pw + vin*ii;  if ii > imax, imax = ii; end
    end
    if t < tEval && imax > Ipk, Ipk = imax; end

    % next stop: tEval if not yet snapped, else tEnd
    if ~snap, tStopNext = tEval; else, tStopNext = tEnd; end

    if slew == 0
        % fixed point: states frozen until the next stop
        if ~snap, e = e + pw*(tEval - t); t = tEval; continue
        else, break; end
    end

    h = num.dt_max;
    hs = num.slewFrac*wspan/slew;  if hs < h, h = hs; end
    if ado > 0
        dist = abs(xo - P.woff);
        if dist > 0, ht = num.tauFrac*dist/ado; if ht < h, h = ht; end, end
    end
    if h < num.dt_min, h = num.dt_min; end
    if h > tStopNext - t, h = tStopNext - t; end
    if h <= 0, h = num.dt_min; end

    if t < tEval, e = e + pw*h; end
    for i = 1:N
        xi = x(i) + dx(i)*h;
        if xi < won, xi = won; elseif xi > P.woff, xi = P.woff; end
        x(i) = xi;
    end
    xo = xo + dxo*h;
    if xo < won, xo = won; elseif xo > P.woff, xo = P.woff; end
    t = t + h;

    ro = Ron(N+1) + Rr(N+1)*min(max((xo-won)/wspan,0),1);
    if t <= tEval + 1e-24 && ro > RoutMax, RoutMax = ro; end
    if isnan(tcr) && Rprev < R0min && ro >= R0min
        tcr = (t-h) + h*(R0min - Rprev)/max(ro - Rprev, eps);
        mRetCross = retMargin(x, pattern, P, crit, N);
    end
    Rprev = ro;
    if snap && ~isnan(tcr), break; end   % snapshot taken and crossing found
end
if ~snap   % loop left before tEval (cannot happen, kept for safety)
    ET = e;  RoutT = ro;  RoutMaxT = RoutMax;  mRetT = retMargin(x, pattern, P, crit, N);
end
s.tCross = tcr;  s.ET = ET;  s.RoutT = RoutT;  s.RoutMaxT = RoutMaxT;
s.mRet = mRetT;  s.mRetCross = mRetCross;  s.Ipk = Ipk;
end

% minimum remaining fraction of the operand-disturb band (1 = untouched,
% <0 = operand left its band). Monotonic trajectories -> value at the
% snapshot is the worst value over [0, tEval].

function m = retMargin(x, pattern, P, crit, N)
m = inf;  wspan = P.woff - P.won;
for i = 1:N
    ri = P.Ron(i) + (P.Roff(i)-P.Ron(i))*min(max((x(i)-P.won)/wspan,0),1);
    if pattern(i) == 1, mi = (crit.RonH(i) - ri)/crit.holdW1(i);
    else,               mi = (ri - crit.RoffH(i))/crit.holdW0(i); end
    if mi < m, m = mi; end
end
end

function dx = dxdtD(Vm, x, P, d)
s = min(max((x - P.won)/(P.woff - P.won),0),1);
if Vm > P.von(d)
    dx = (1 - (s-1)^(2*P.pwin)) * P.kon(d) * ((Vm/P.von(d))-1)^P.alphaon(d);
elseif Vm < P.voff(d)
    dx = (1 - s^(2*P.pwin)) * P.koff(d) * ((Vm/P.voff(d))-1)^P.alphaoff(d);
else
    dx = 0;
end
end
% NOTE: the smoothGT/smoothLT factors of the original solver equal 1 on the
% active branches (they are only <1 inside the dead zone, where dx = 0
% anyway), so they are omitted here without changing any result.


%% =======================================================================
%  HELPERS
%% =======================================================================

function c = criteriaMM(P, num, N)
% bands relative to each device's own endpoint
c.R0min  = P.Roff*(1 - num.bandFrac);
c.R1max  = P.Ron *(1 + num.bandFrac);
c.RonH   = P.Ron *(1 + num.holdFrac);
c.RoffH  = P.Roff*(1 - num.holdFrac);
c.bandW1 = num.bandFrac*P.Ron;   c.bandW0 = num.bandFrac*P.Roff;
c.holdW1 = num.holdFrac*P.Ron;   c.holdW0 = num.holdFrac*P.Roff;
end

function pats = allPatterns(N)
pats = zeros(2^N, N);
for m = 0:2^N-1, pats(m+1,:) = bitget(m, 1:N); end
end

function n = gateName(N)
if N == 1, n = 'NOT'; else, n = sprintf('NOR%d', N); end
end


%% =======================================================================
%  FULL-ADDER SOLVER (identical to full_adder_margin_mismatch.m)
%% =======================================================================
function rr = runFA(vec, P, sw, num, prog, Vapp, T, SCH, stepwise)
x = zeros(15,1);  logic = ones(15,1);  logic(1:3) = vec(:);
for m = 1:3
    if vec(m) == 1, x(m) = P.won; else, x(m) = P.woff; end
end
Einit = 0;
for m = 4:15                                     % parallel preset, own params
    [x(m), e] = presetSET(P, m, sw, num, prog.Vset, prog.Tset);
    Einit = Einit + e;
end
rr.ok = true;  rr.failType = 0;  rr.failCycle = 0;  rr.failGate = '';
rr.failOut = 0; rr.failRout = nan; rr.failR0min = nan; rr.failRin = [];
rr.minW = inf;  rr.minR = inf;  rr.Einit = Einit;  rr.Ecomp = 0;
[ok, mW, mR, ~] = checkStates(x, logic, P, num, 4:15);
rr.minW = min(rr.minW, mW);  rr.minR = min(rr.minR, mR);
if ~ok, rr.ok = false; rr.failType = 1; rr.failCycle = 1; return; end

for q = 1:numel(SCH)
    ins = SCH(q).inputs;  out = SCH(q).out;
    expected = double(~any(logic(ins)));
    Rin0 = zeros(1,numel(ins));
    for k = 1:numel(ins), Rin0(k) = Rdev(x(ins(k)), P, ins(k)); end
    [x, e, swOK, swBad] = gateStep(x, ins, out, logic, expected, P, sw, num, Vapp, T, stepwise);
    rr.Ecomp = rr.Ecomp + e;
    logic(out) = expected;
    [ok, mW, mR, bad] = checkStates(x, logic, P, num, out);
    rr.minW = min(rr.minW, mW);  rr.minR = min(rr.minR, mR);
    if ~ok || ~swOK
        rr.ok = false;  rr.failCycle = SCH(q).cycle;  rr.failGate = SCH(q).gate;
        if ~swOK, bad = swBad; end
        if bad == out, rr.failType = 1; else, rr.failType = 2; end
        rr.failOut = out;  rr.failRout = Rdev(x(out), P, out);
        rr.failR0min = P.Roff(out)*(1 - num.bandFrac);
        rr.failRin = Rin0;
        return
    end
end
% final decode (retention band: S and Cout are held after being written,
% as in full_adder_joint_corner_analysis_final.m)
S = mod(sum(vec),2);  C = double(sum(vec) >= 2);
if decode(x(15),P,15,num) ~= S || decode(x(7),P,7,num) ~= C
    rr.ok = false;  rr.failType = 1;  rr.failCycle = 13;
end
end

% MAGIC gate on the actual state vector. Stepwise mode checks, after every
% step, the retention band of every participating input and, for a held
% output (expected = 1), the write band of the output.

function [xAll, E, ok, badDev] = gateStep(xAll, ins, out, logic, expected, P, sw, num, V, T, stepwise)
N = numel(ins);  x = xAll(ins);  xo = xAll(out);
won = P.won;  woff = P.woff;  wspan = woff - won;
t = 0;  E = 0;  ok = true;  badDev = 0;  dx = zeros(N,1);  r = zeros(N,1);
while t < T
    ginv = 0;
    for i = 1:N, r(i) = Rdev(x(i), P, ins(i)); ginv = ginv + 1/r(i); end
    rin = 1/ginv;  ro = Rdev(xo, P, out);
    I = V/(sw.Rseries + rin + ro);  vin = I*rin;  vout = I*ro;
    slew = 0;
    for i = 1:N
        dx(i) = dxdtD(vin, x(i), P, ins(i));  slew = max(slew, abs(dx(i)));
    end
    dxo = dxdtD(-vout, xo, P, out);  slew = max(slew, abs(dxo));
    pw = abs(vout*I);  for i = 1:N, pw = pw + vin*vin/r(i); end
    if slew == 0, E = E + pw*(T - t); break; end
    h = num.dt_max;  hs = num.slewFrac*wspan/slew;  if hs < h, h = hs; end
    dist = min(abs(xo-won), abs(woff-xo));
    if abs(dxo) > 0 && dist > 0, ht = num.tauFrac*dist/abs(dxo); if ht < h, h = ht; end, end
    if h < num.dt_min, h = num.dt_min; end
    if h > T - t, h = T - t; end
    if h <= 0, break; end
    E = E + pw*h;
    for i = 1:N, x(i) = min(max(x(i) + dx(i)*h, won), woff); end
    xo = min(max(xo + dxo*h, won), woff);
    t = t + h;
    if stepwise
        for i = 1:N
            d = ins(i);  rg = P.Roff(d) - P.Ron(d);  Ri = Rdev(x(i), P, d);
            if logic(d) == 1 && Ri > P.Ron(d) *(1 + num.holdFrac*(1+num.marginTol)), ok = false; badDev = d; end
            if logic(d) == 0 && Ri < P.Roff(d)*(1 - num.holdFrac*(1+num.marginTol)), ok = false; badDev = d; end
        end
        if expected == 1
            rg = P.Roff(out) - P.Ron(out);
            if Rdev(xo,P,out) > P.Ron(out)*(1 + num.bandFrac*(1+num.marginTol)), ok = false; badDev = out; end
        end
        if ~ok, break; end
    end
end
xAll(ins) = x;  xAll(out) = xo;
end

function [xEnd, E] = presetSET(P, m, sw, num, V, T)
x = P.woff;  t = 0;  E = 0;  won = P.won;  woff = P.woff;  wspan = woff-won;
while t < T
    R = Rdev(x, P, m);  I = V/(sw.Rseries + R);  Vm = I*R;
    dx = dxdtD(Vm, x, P, m);  slew = abs(dx);  pw = abs(Vm*I);
    if slew == 0, E = E + pw*(T-t); break; end
    h = num.dt_max;  hs = num.slewFrac*wspan/slew;  if hs < h, h = hs; end
    dist = min(abs(x-won), abs(woff-x));
    if dist > 0, ht = num.tauFrac*dist/slew; if ht < h, h = ht; end, end
    if h < num.dt_min, h = num.dt_min; end
    if h > T - t, h = T - t; end
    if h <= 0, break; end
    E = E + pw*h;  x = min(max(x + dx*h, won), woff);  t = t + h;
end
xEnd = x;
end

% margins normalised by the applicable band width: 1 = on the rail, 0 = band edge

function [ok, minW, minR, bad] = checkStates(x, logic, P, num, fresh)
ok = true;  minW = inf;  minR = inf;  bad = 0;
for m = 1:15
    rg = P.Roff(m) - P.Ron(m);  R = Rdev(x(m), P, m);
    isF = any(fresh == m);
    if isF, f = num.bandFrac; else, f = num.holdFrac; end
    if logic(m) == 1, w = f*P.Ron(m);  mg = (P.Ron(m) + w - R)/w;
    else,             w = f*P.Roff(m); mg = (R - (P.Roff(m) - w))/w; end
    if isF, minW = min(minW, mg); else, minR = min(minR, mg); end
    if mg < -num.marginTol && ok, ok = false; bad = m; end
end
end

function b = decode(x, P, m, num)
rg = P.Roff(m) - P.Ron(m);  R = Rdev(x, P, m);
if R <= P.Ron(m)*(1 + num.holdFrac), b = 1;
elseif R >= P.Roff(m)*(1 - num.holdFrac), b = 0;
else, b = -1; end
end

function R = Rdev(x, P, m)
s = min(max((x - P.won)/(P.woff - P.won), 0), 1);
R = P.Ron(m) + (P.Roff(m) - P.Ron(m))*s;
end

function PC = jointCorners(p0, PNAME, JOINT)
PC = cell(257,1);  PC{1} = expandP(p0, PNAME, ones(1,8));
for mm = 0:255
    mult = zeros(1,8);
    for b = 1:8, mult(b) = JOINT(b, 1 + bitget(mm,b)); end
    PC{mm+2} = expandP(p0, PNAME, mult);
end
end

function P = expandP(p0, PNAME, mult)
P = p0;
for j = 1:numel(PNAME), P.(PNAME{j}) = p0.(PNAME{j})*mult(j)*ones(1,15); end
end

function s = cornerLabel(PNAME, JOINT, c)
if c == 1, s = 'nominal'; return; end
mm = c - 2;  s = '';
for b = 1:numel(PNAME), s = [s sprintf('%s x%.2f ', PNAME{b}, JOINT(b, 1 + bitget(mm,b)))]; end %#ok<AGROW>
end

function S = talatiSchedule()
S = struct('cycle',{},'gate',{},'inputs',{},'out',{});
S(1)  = mkStep(2,'NOR2',[1 2],4);     S(2)  = mkStep(3,'NOR2',[2 3],5);
S(3)  = mkStep(4,'NOR2',[3 1],6);     S(4)  = mkStep(5,'NOR3',[4 5 6],7);
S(5)  = mkStep(6,'NOT',1,8);          S(6)  = mkStep(7,'NOT',2,9);
S(7)  = mkStep(8,'NOT',3,10);         S(8)  = mkStep(9,'NOR3',[8 9 10],11);
S(9)  = mkStep(10,'NOR3',[1 2 3],12); S(10) = mkStep(11,'NOR2',[7 12],13);
S(11) = mkStep(12,'NOR2',[11 13],14); S(12) = mkStep(13,'NOT',14,15);
end

function s = mkStep(cycle, gate, inputs, out)
s.cycle = cycle;  s.gate = gate;  s.inputs = inputs;  s.out = out;
end

