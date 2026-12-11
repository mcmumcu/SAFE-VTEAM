function res = safe_vteam(device, varargin)
%SAFE_VTEAM  Worst-case operating point of VTEAM-based MAGIC gates.
%
%   SAFE-VTEAM finds the compute voltage and pulse duration at which the
%   MAGIC NOT, NOR2 and NOR3 gates switch their output while every input
%   keeps its state, for all joint corners of a set of parameter
%   tolerances. It reports the safe voltage window of each gate, the
%   common window of all gates, the selected operating voltage, the
%   converged operating pulse T_op and the worst-case energy.
%
%   USAGE
%     res = safe_vteam()                    % reference profile of the paper
%     res = safe_vteam(device)              % your own VTEAM parameters
%     res = safe_vteam(device, 'Name', Value, ...)
%
%   DEVICE  (struct; missing fields take the reference value)
%     Ron, Roff        low / high resistance (ohm)          1e3, 300e3
%     von, voff        SET / RESET threshold (V)            1.5, -0.3
%     kon, koff        rate constants (m/s), kon < 0        -216.2, 0.091
%     alphaon,alphaoff threshold exponents                  4, 4
%     won, woff        state boundaries (m)                 0, 3e-9
%     pwin             window-function exponent p           10
%   Polarity: a positive voltage above von drives the device to Ron (SET),
%   a negative voltage below voff drives it to Roff (RESET).
%
%   OPTIONS (Name, Value)
%     'TolOn'        relative tolerance of Ron, von, kon, alphaon   0.15
%     'TolOff'       relative tolerance of Roff, voff, koff, alphaoff 0.30
%     'Tolerances'   struct of [low high] multipliers per parameter, e.g.
%                    struct('Ron',[0.9 1.1]); overrides TolOn/TolOff for
%                    the parameters it names. A parameter with [1 1] is
%                    held at its nominal value.
%     'Voltages'     compute amplitudes to test (V)        1.00:0.02:1.60
%                    Choose a grid that brackets the window of your
%                    device; an empty window is reported with its cause.
%     'Budget'       compute-time budget (s)                10e-9
%     'WriteBand'    write band, fraction of the endpoint   1e-3
%     'HoldBand'     retention band, fraction of the endpoint 1e-2
%     'GuardFrac'    part of the window width kept below its top edge 0.15
%     'Objective'    'energy' | 'edp' | 'delay'             'energy'
%     'Gates'        fan-ins to analyse, subset of [1 2 3]  [1 2 3]
%     'SwitchR'      on-resistance of each switch (ohm)     2
%     'nSwitch'      switches in series with the gate       2
%     'OperandState' 'bandEdge' | 'ideal'                   'bandEdge'
%     'InputCriterion' 'resistance' | 'voltage'             'resistance'
%     'Converge'     derive the converged pulse T_op         true
%     'TopResolution' rounding of T_op (s)                  1e-13
%     'Plot'         draw and save the summary figure       true
%     'OutDir'       folder for the result file and figure  pwd
%     'Name'         base name of the output files          'safe_vteam'
%     'Parallel'     use parfor (needs Parallel Computing Toolbox) true
%     'Family'       also run the paired-family diagnosis   true
%                    (false: joint corners only, faster)
%     'ProgressFcn'  function handle called with a status message  []
%                    between the stages of the run (used by the
%                    graphical interface safe_vteam_app)
%
%   OUTPUT  (struct)
%     res.gate(i)        name, window [Vlo Vhi], V, T, E at the gate optimum,
%                        limiting corner, T/T_nominal, rejection reasons
%     res.common         window, V (operating voltage), T (base-step pulse),
%                        Top (converged pulse), Esum, setBy
%     res.drift          largest operand drift at the operating point
%     res.convergence    base / fine / converged crossing times per gate
%     res.device, res.options, res.corners (number), res.R (raw results)
%
%   EXAMPLE  (illustrative values; an empty window is reported with its cause)
%     d = struct('Ron',2e3,'Roff',100e3,'von',1.2,'voff',-0.4);
%     res = safe_vteam(d, 'Voltages', 0.8:0.02:1.6, 'TolOn',0.10,'TolOff',0.20);
%     fprintf('V = %.2f V, T_op = %.4f ns\n', res.common.V, res.common.Top*1e9);
%
%   With the defaults, safe_vteam() reproduces Section 3.3 of the paper:
%   common window 1.16-1.32 V, V = 1.28 V, T_op = 6.5076 ns.
%
%   Reference: M. C. Mumcu, Z. G. Cam Taskiran, U. E. Ayten, "SAFE-VTEAM
%   framework for the worst-case design of memristor-aided logic under
%   common-mode parameter variation".
%   Same solver as paper/magic_logic_corner_analysis.m.

% ---------------------------------------------------------------- inputs
if nargin < 1 || isempty(device), device = struct(); end
ref = struct('Ron',1e3,'Roff',300e3,'von',1.5,'voff',-0.3, ...
             'alphaon',4,'alphaoff',4,'kon',-216.2,'koff',0.091, ...
             'won',0,'woff',3e-9,'deltav',0.1,'pwin',10);
p = ref;
fn = fieldnames(device);
for i = 1:numel(fn)
    if ~isfield(ref, fn{i})
        error('safe_vteam:field', 'Unknown device field ''%s''.', fn{i});
    end
    p.(fn{i}) = device.(fn{i});
end
checkDevice(p);

o = struct('TolOn',0.15,'TolOff',0.30,'Tolerances',struct(), ...
           'Voltages',linspace(1.00,1.60,31).','Budget',10e-9, ...
           'WriteBand',1e-3,'HoldBand',1e-2,'GuardFrac',0.15, ...
           'Objective','energy','Gates',[1 2 3],'SwitchR',2,'nSwitch',2, ...
           'OperandState','bandEdge','InputCriterion','resistance', ...
           'Converge',true,'TopResolution',1e-13,'Plot',true, ...
           'OutDir',pwd,'Name','safe_vteam','Parallel',true,'Family',true, ...
           'ProgressFcn',[]);
if mod(numel(varargin),2) ~= 0
    error('safe_vteam:args', 'Options must be given as Name, Value pairs.');
end
for i = 1:2:numel(varargin)
    k = varargin{i};
    hit = find(strcmpi(fieldnames(o), k), 1);
    if isempty(hit), error('safe_vteam:option', 'Unknown option ''%s''.', k); end
    names = fieldnames(o);
    o.(names{hit}) = varargin{i+1};
end
o.Voltages = sort(o.Voltages(:));
o.Gates = sort(unique(o.Gates(:).'));
if any(~ismember(o.Gates, [1 2 3]))
    error('safe_vteam:gates', 'Gates must be a subset of [1 2 3].');
end

cfg.cornerMode     = 'joint';
cfg.objective      = lower(o.Objective);
cfg.guardFrac      = o.GuardFrac;
cfg.bracketPad     = Inf;
cfg.inputCriterion = o.InputCriterion;
cfg.operandState   = o.OperandState;
cfg.topResolution  = o.TopResolution;
cfg.pruneInertParams = false;
cfg.perFamily      = o.Family;
cfg.makePlots      = o.Plot;
cfg.verbose        = false;
cfg.figWidth = 17.0;  cfg.figHeight = 12.0;  cfg.legendBelow = true;

if o.Parallel
    try
        if isempty(gcp('nocreate'))
            progress(o, 'Starting the parallel pool ...');
            parpool;
        end
    catch
        % no Parallel Computing Toolbox: parfor runs as a normal loop
    end
end

sw.Ron_on = o.SwitchR;  sw.nSwitch = o.nSwitch;

num.budget   = o.Budget;
num.dt_max   = 0.5e-12;
num.dt_min   = 1e-16;
num.slewFrac = 0.01;
num.tauFrac  = 0.05;
num.bandFrac = o.WriteBand;
num.holdFrac = o.HoldBand;
num.vMargin  = 1e-3;
num.voltageCrit = strcmpi(cfg.inputCriterion, 'voltage');
switch lower(cfg.operandState)
    case 'ideal',    num.x1off = 0;            num.x0offHold = 0;
    case 'bandedge', num.x1off = num.bandFrac; num.x0offHold = [0 num.bandFrac];
    otherwise, error('safe_vteam:state', 'OperandState must be ''ideal'' or ''bandEdge''.');
end

% ---- tolerance multipliers ------------------------------------------------
onP  = {'Ron','von','kon','alphaon'};
offP = {'Roff','voff','koff','alphaoff'};
allP = {'Ron';'Roff';'von';'voff';'kon';'koff';'alphaon';'alphaoff'};  % order of the paper
JOINT = cell(0,3);
tolTab = cell(numel(allP),3);
for i = 1:numel(allP)
    f = allP{i};
    if ismember(f, onP), m = [1-o.TolOn, 1+o.TolOn]; else, m = [1-o.TolOff, 1+o.TolOff]; end
    m = round(m*1e12)/1e12;   % 1-0.15 -> exactly the literal 0.85 of the paper scripts
    if isfield(o.Tolerances, f), m = sort(o.Tolerances.(f)(:).'); end
    tolTab(i,:) = {f, m(1), m(2)};
    if m(1) ~= 1 || m(2) ~= 1
        JOINT(end+1,:) = {f, m(1), m(2)}; %#ok<AGROW>
    end
end
% paired families (diagnosis only), same multipliers as the joint set
FAM = { 'ron_roff',         'Ron',     'Roff',     'R_{on} x R_{off}'
        'von_voff',         'von',     'voff',     'v_{on} x v_{off}'
        'kon_koff',         'kon',     'koff',     'k_{on} x k_{off}'
        'alphaon_alphaoff', 'alphaon', 'alphaoff', '\alpha_{on} x \alpha_{off}' };
ONMULT  = round([1-o.TolOn 1 1+o.TolOn]*1e12)/1e12;
OFFMULT = round([1-o.TolOff 1 1+o.TolOff]*1e12)/1e12;

% ---------------------------------------------------------------- run
tRun = tic;
CF = buildFamilyCorners(p, FAM, ONMULT, OFFMULT);
CJ = buildJointCorners(p, JOINT);
fprintf('\nSAFE-VTEAM\n');
fprintf('joint corner set : 2^%d + nominal = %d corners\n', size(JOINT,1), numel(CJ.q));
fprintf('voltages         : %d points, %.3f to %.3f V\n', numel(o.Voltages), ...
        o.Voltages(1), o.Voltages(end));
fprintf('compute budget   : %.2f ns, write band %.3g, retention band %.3g\n', ...
        num.budget*1e9, num.bandFrac, num.holdFrac);

R = cell(numel(o.Gates),1);
for i = 1:numel(o.Gates)
    g = makeGate(o.Gates(i), o.Voltages);
    progress(o, sprintf('%s (gate %d of %d): %d voltages, %d joint corners ...', ...
             g.name, i, numel(o.Gates), numel(o.Voltages), numel(CJ.q)));
    fprintf('\nrunning %s ...\n', g.name);
    R{i} = analyseGate(g, CF, CJ, sw, num, cfg);
    printGate(R{i}, cfg);
end
printSummary(R, cfg);
[Vc, Tc] = printCommonPoint(R, cfg);
Top = nan;  CONV = [];  DR = [];
if ~isnan(Vc) && o.Converge
    progress(o, sprintf('Converged pulse at %.3f V ...', Vc));
    [Top, CONV] = convergedPulse(R, CJ, sw, num, Vc, Tc, cfg);
    progress(o, 'Operand drift at the operating point ...');
    DR = reportOperandDrift(R, CJ, sw, num, Vc, Top);
end

% ---------------------------------------------------------------- output
res.device  = p;
res.options = o;
res.options.ProgressFcn = [];   % a callback is not stored in the result file
res.tolerances = cell2struct(tolTab(:,2:3), {'low','high'}, 2);
for i = 1:numel(allP), res.tolerances(i).name = allP{i}; end
res.corners = numel(CJ.q);
for i = 1:numel(R)
    r = R{i};
    G.name = r.g.name;
    if any(r.valid), G.window = [r.interval(1,1) r.interval(end,2)]; else, G.window = [nan nan]; end
    G.intervals = r.interval;
    G.V = r.star.V;  G.T = r.star.T;  G.E = r.star.E;  G.Ipeak = r.star.Ipeak;
    G.rho = r.star.rho;  G.limitingCorner = r.star.corner;
    G.familyWindows = r.famInterval;
    G.sweep = struct('V', r.V, 'valid', r.valid, 'T', r.T, 'E', r.E, ...
                     'Tnominal', r.Tnom, 'reason', {r.mech});
    res.gate(i) = G; %#ok<AGROW>
end
ok = true(size(o.Voltages));  Tm = zeros(size(o.Voltages));  Es = zeros(size(o.Voltages));
who = repmat({''}, size(o.Voltages));
for i = 1:numel(R)
    ok = ok & R{i}.valid;
    for k = 1:numel(o.Voltages)
        if R{i}.valid(k)
            if R{i}.T(k) > Tm(k), Tm(k) = R{i}.T(k); who{k} = R{i}.g.name; end
            Es(k) = Es(k) + R{i}.E(k);
        end
    end
end
C.window = [nan nan];  C.V = Vc;  C.T = Tc;  C.Top = Top;  C.Esum = nan;  C.setBy = '';
if any(ok)
    iv = mergeContiguous(o.Voltages, ok);
    C.window = [iv(1,1) iv(end,2)];
    k = find(abs(o.Voltages - Vc) < 1e-12, 1);
    if ~isempty(k), C.Esum = Es(k); C.setBy = who{k}; end
end
res.common = C;
res.convergence = CONV;
res.drift = DR;
res.R = R;
res.runtime = toc(tRun);

if ~exist(o.OutDir, 'dir'), mkdir(o.OutDir); end
progress(o, 'Saving the results ...');
matFile = fullfile(o.OutDir, [o.Name '_results.mat']);
save(matFile, 'res', '-v7');
fprintf('\nResults saved: %s\n', matFile);
if cfg.makePlots
    fig = plotAll(R, cfg);
    pdfFile = fullfile(o.OutDir, [o.Name '_figure.pdf']);
    try
        exportgraphics(fig, pdfFile, 'ContentType','vector', 'BackgroundColor','white');
    catch
        print(fig, pdfFile, '-dpdf');
    end
    fprintf('Figure saved : %s\n', pdfFile);
end

fprintf('\n================================================================\n');
fprintf(' RESULT\n');
fprintf('================================================================\n');
if any(ok)
    fprintf(' common safe window : %.3f - %.3f V\n', C.window);
    fprintf(' operating voltage  : %.3f V\n', C.V);
    if ~isnan(C.Top)
        fprintf(' operating pulse    : %.4f ns (converged, T_op)\n', C.Top*1e9);
    else
        fprintf(' operating pulse    : %.4f ns (base step limits)\n', C.T*1e9);
    end
else
    fprintf(' The gate windows do not intersect on this voltage grid.\n');
    fprintf(' Widen ''Voltages'' or ''Budget'', or check the tolerances.\n');
end
fprintf(' run time           : %.1f min\n', res.runtime/60);
fprintf('================================================================\n');
end


%% ======================================================================
%  PROGRESS MESSAGES (graphical interface)
%% ======================================================================
function progress(o, msg)
if isempty(o.ProgressFcn), return; end
try
    o.ProgressFcn(msg);
catch
    % a closed window or a faulty callback must not stop the analysis
end
end


%% ======================================================================
%  INPUT CHECK
%% ======================================================================
function checkDevice(p)
assert(p.Roff > p.Ron && p.Ron > 0, 'safe_vteam:device', 'Need 0 < Ron < Roff.');
assert(p.von > 0 && p.voff < 0, 'safe_vteam:device', ...
    'Polarity: von > 0 (SET to Ron) and voff < 0 (RESET to Roff).');
assert(p.kon < 0 && p.koff > 0, 'safe_vteam:device', ...
    'Polarity: kon < 0 and koff > 0 (see the paper, Eq. 3).');
assert(p.woff > p.won, 'safe_vteam:device', 'Need woff > won.');
end


%% ======================================================================
%  ONE GATE
%% ======================================================================
function out = analyseGate(g, CF, CJ, sw, num, cfg)

if ~cfg.perFamily
    % joint corners only (no paired-family diagnosis)
    nV = numel(g.V);
    out.g = g;  out.V = g.V;
    out.CF = struct('nFam',0,'famName',{{}},'famTag',{{}});
    out.famOK = false(nV,0);  out.famInterval = {};
    out.famT = nan(nV,1);     out.famIntervalAll = zeros(0,2);
    B = sweepSet(g, CJ, sw, num);
    out.CS = CJ;
    out.T = B.T;  out.E = B.E;  out.Ipeak = B.Ipeak;  out.EDP = B.E .* B.T;
    out.valid = B.valid;  out.mech = B.mech;
    out.Tnom = B.Tnom;  out.rho = B.T ./ B.Tnom;
    out.limCorner = B.limCorner;  out.limPat = B.limPat;
    out.interval = mergeContiguous(g.V, B.valid);
    out.star = pickOptimum(out, cfg);
    out.star.Tfamily = nan;  out.star.interact = nan;
    return
end

% ---- stage A: family sweep over the whole range (all 36 corners share
%      one pulse per voltage) ----
A = sweepSet(g, CF, sw, num);

out.g = g;  out.V = g.V;  out.CF = CF;
% Each family's window is a full sweep of that family's nine corners, with
% the same admission rule as everywhere else. It is NOT derived from the
% crossing times alone: minDuration only exercises the switching patterns,
% so the all-zero hold pattern -- which is what actually disturbs the
% inputs -- would never be tested.
out.famOK = false(numel(g.V), CF.nFam);
out.famInterval = cell(CF.nFam,1);
for f = 1:CF.nFam
    Af = sweepSet(g, subsetCorners(CF, CF.fam == f), sw, num);
    out.famOK(:,f) = Af.valid;
    out.famInterval{f} = mergeContiguous(g.V, Af.valid);
end
out.famT = A.T;
out.famIntervalAll = mergeContiguous(g.V, A.valid);

% ---- stage B: joint corners ----
if strcmpi(cfg.cornerMode,'family') || ~any(A.valid)
    B = A;  CS = CF;
else
    mask = A.valid;
    lo = max(1, find(mask,1,'first') - cfg.bracketPad);
    hi = min(numel(g.V), find(mask,1,'last') + cfg.bracketPad);
    mask(lo:hi) = true;
    fprintf('   family bracket %d/%d pts -> joint sweep over %d pts\n', ...
        sum(A.valid), numel(g.V), sum(mask));
    B = sweepSet(g, CJ, sw, num, mask);
    CS = CJ;
end

out.CS = CS;
out.T = B.T;  out.E = B.E;  out.Ipeak = B.Ipeak;  out.EDP = B.E .* B.T;
out.valid = B.valid;  out.mech = B.mech;
out.Tnom = B.Tnom;  out.rho = B.T ./ B.Tnom;
out.limCorner = B.limCorner;  out.limPat = B.limPat;
out.interval = mergeContiguous(g.V, B.valid);
out.star = pickOptimum(out, cfg);

if ~isnan(out.star.k) && ~isnan(A.T(out.star.k))
    out.star.Tfamily  = A.T(out.star.k);
    out.star.interact = out.star.T / A.T(out.star.k);
else
    out.star.Tfamily = nan;  out.star.interact = nan;
end
end


%% ======================================================================
%  SWEEP ONE CORNER SET
%% ======================================================================
function S = sweepSet(g, CS, sw, num, mask)
nV = numel(g.V);  nC = numel(CS.q);
if nargin < 5, mask = true(nV,1); end

S.tc = nan(nC, nV);
S.T  = nan(nV,1);  S.E = nan(nV,1);  S.Ipeak = nan(nV,1);
S.Tnom = nan(nV,1);  S.valid = false(nV,1);
S.limCorner = zeros(nV,1);  S.limPat = zeros(nV,1);
S.mech = repmat({''}, nV, 1);

for k = 1:nV
    if ~mask(k), continue; end
    V = g.V(k);

    % Corners are independent: parallel over corners (runs serially if the
    % Parallel Computing Toolbox is absent).
    tcCol = nan(nC,1);
    why   = repmat({''}, nC, 1);
    parfor c = 1:nC
        [tcCol(c), why{c}] = minDuration(g, CS.q{c}, sw, num, V);
    end
    S.tc(:,k) = tcCol;

    S.Tnom(k) = S.tc(CS.nomIdx, k);    % nominal pulse, even if a corner fails
    if any(isnan(S.tc(:,k)))
        bad = find(isnan(S.tc(:,k)), 1);
        S.mech{k} = sprintf('%s [%s]', why{bad}, CS.name{bad});
        continue
    end

    [Tk, S.limCorner(k)] = max(S.tc(:,k));

    % Replay every corner at the common pulse. All corners are evaluated,
    % and the FIRST failing corner by index is reported, so the result is
    % identical to the serial loop.
    okC = false(nC,1); eC = zeros(nC,1); ipkC = zeros(nC,1);
    ipC = zeros(nC,1); msgC = repmat({''}, nC, 1);
    parfor c = 1:nC
        [okC(c), eC(c), ipkC(c), ipC(c), msgC{c}] = ...
            validateAndEnergy(g, CS.q{c}, sw, num, V, Tk);
    end
    okAll = all(okC);  Ek = 0;  Ik = 0;  lp = 0;
    if ~okAll
        cBad = find(~okC, 1);
        S.mech{k} = sprintf('%s [%s]', msgC{cBad}, CS.name{cBad});
    else
        for c = 1:nC
            if eC(c) > Ek, Ek = eC(c); lp = ipC(c); end
            Ik = max(Ik, ipkC(c));
        end
    end

    if okAll
        S.valid(k) = true;  S.T(k) = Tk;  S.E(k) = Ek;
        S.Ipeak(k) = Ik;    S.limPat(k) = lp;
    end
end
end


%% ======================================================================
%  MINIMUM DURATION AT ONE CORNER
%  The slowest switching pattern sets the pulse the gate needs.
%% ======================================================================
function [tmin, why] = minDuration(g, q, sw, num, V)
crit = criteria(q, num);
why = '';  tmin = 0;
opt.stopAtCross    = true;    % pass 1 only needs the crossing instant
opt.abortOnDisturb = true;    % a disturbed point is rejected anyway
opt.voltageCrit    = num.voltageCrit;
opt.x1off = num.x1off;  opt.x0off = 0;   % slowest switching start
for ip = 1:size(g.pats,1)
    if ~any(g.pats(ip,:)), continue; end          % hold pattern handled later
    s = runGate(g.N, q, sw, num, V, g.pats(ip,:), num.budget, crit, opt);
    if s.disturbed
        tmin = nan;  why = disturbMsg(num.voltageCrit);  return
    end
    if isnan(s.tCross)
        tmin = nan;  why = 'output did not switch within the budget';  return
    end
    tmin = max(tmin, s.tCross);
end
end


%% ======================================================================
%  RE-VALIDATION AND ENERGY AT THE COMMON GUARD TIME
%% ======================================================================
function [ok, E, Ipk, limPat, msg] = validateAndEnergy(g, q, sw, num, V, T)
crit = criteria(q, num);
ok = true;  msg = '';  E = 0;  Ipk = 0;  limPat = 0;

opt.stopAtCross    = false;   % the whole guard time is needed for the energy
opt.abortOnDisturb = true;
opt.voltageCrit    = num.voltageCrit;
opt.x1off = num.x1off;
for ip = 1:size(g.pats,1)
  if any(g.pats(ip,:)), x0list = 0; else, x0list = num.x0offHold; end
  for x0 = x0list
    opt.x0off = x0;
    s = runGate(g.N, q, sw, num, V, g.pats(ip,:), T, crit, opt);

    if s.disturbed
        ok = false;  msg = disturbMsg(num.voltageCrit);  return
    end
    if ~s.inputsHeld
        ok = false;  msg = 'input state drifted out of its retention band';  return
    end
    if any(g.pats(ip,:))
        if s.RoutEnd < crit.R0min - crit.resTol
            ok = false;  msg = 'output missed the logic-0 band';  return
        end
    else
        if s.RoutMax > crit.R1max + crit.resTol
            ok = false;  msg = 'hold pattern lost the logic-1 output';  return
        end
    end

    if s.Etot > E, E = s.Etot; limPat = ip; end
    Ipk = max(Ipk, s.Ipeak);
  end
end
end


%% ======================================================================
%  SOLVER : N inputs in parallel, in series with the output memristor.
%  Inputs see +v_in (SET direction), the output sees -v_out (RESET).
%  The output starts at logic-1 (Ron) and must reach logic-0.
%% ======================================================================
function s = runGate(N, p, sw, num, Vapp, pattern, Tstop, crit, opt)
%  The inner loop is executed millions of times, so it is written without
%  arrayfun or anonymous handles, and memR is inlined. Three exact early
%  exits are used:
%    - a fixed point (no state moves) is integrated in closed form,
%    - pass 1 stops at the crossing,
%    - a disturbed point aborts immediately, since it is rejected anyway.
%  None of these changes any reported value.

Ron = p.Ron;  Rrng = p.Roff - p.Ron;
won = p.won;  wspan = p.woff - p.won;
von = p.von;

x  = zeros(N,1);
r  = zeros(N,1);
dx = zeros(N,1);
if isfield(opt,'x1off'), x1off = opt.x1off; else, x1off = 0; end
if isfield(opt,'x0off'), x0off = opt.x0off; else, x0off = 0; end
for i = 1:N
    if pattern(i) == 1, x(i) = p.won + x1off*(p.Ron/Rrng)*wspan;
    else,               x(i) = p.woff - x0off*(p.Roff/Rrng)*wspan; end
end
xStart = x;
xo = p.won;   % output: ideal Ron is the slowest start for switching; in the
              % hold pattern the output does not move, so its start is immaterial
Rsw = sw.nSwitch*sw.Ron_on;

R0min  = crit.R0min;
vHi    = crit.vHi;
RonH   = crit.RonH  + crit.resTol;
RoffH  = crit.RoffH - crit.resTol;

t = 0;  e = 0;  Ipk = 0;  vinMax = 0;  tcr = nan;
held = true;  disturbed = false;  vTouched = false;
RoutMax = Ron + Rrng*min(max((xo-won)/wspan,0),1);
Rprev = RoutMax;

while t < Tstop
    % ---- network solve (memR inlined) ----
    ginv = 0;
    for i = 1:N
        r(i) = Ron + Rrng*min(max((x(i)-won)/wspan,0),1);
        ginv = ginv + 1/r(i);
    end
    rin = 1/ginv;
    ro  = Ron + Rrng*min(max((xo-won)/wspan,0),1);

    Itot = Vapp/(Rsw + rin + ro);
    vin  = Itot*rin;
    vout = Itot*ro;
    if vin > vinMax, vinMax = vin; end

    if vin >= vHi
        vTouched = true;
        if opt.voltageCrit
            disturbed = true;
            if opt.abortOnDisturb, break; end
        end
    end

    % ---- derivatives. Inputs are motionless unless vin exceeds von. ----
    if vin > von
        for i = 1:N, dx(i) = dxdt(vin, x(i), p); end
        slew = max(abs(dx(1:N)));
    else
        dx(1:N) = 0;
        slew = 0;
    end
    dxo = dxdt(-vout, xo, p);
    ado = abs(dxo);
    if ado > slew, slew = ado; end

    % ---- power bookkeeping for this step ----
    pw = 0;  imax = abs(Itot);
    for i = 1:N
        ii = vin/r(i);
        pw = pw + vin*ii;
        if ii > imax, imax = ii; end
    end
    pw = abs(pw) + abs(vout*Itot);
    if imax > Ipk, Ipk = imax; end

    % ---- fixed point: power is constant for the rest of the budget ----
    if slew == 0
        e = e + pw*(Tstop - t);
        break
    end

    % ---- adaptive step ----
    h = num.dt_max;
    hs = num.slewFrac*wspan/slew;
    if hs < h, h = hs; end
    if ado > 0
        dist = abs(xo - p.woff);
        if dist > 0
            ht = num.tauFrac*dist/ado;
            if ht < h, h = ht; end
        end
    end
    if h < num.dt_min, h = num.dt_min; end
    if h > Tstop - t, h = Tstop - t; end
    if h <= 0, break; end

    e = e + pw*h;

    for i = 1:N
        xi = x(i) + dx(i)*h;
        if xi < p.won, xi = p.won; elseif xi > p.woff, xi = p.woff; end
        x(i) = xi;
    end
    xo = xo + dxo*h;
    if xo < p.won, xo = p.won; elseif xo > p.woff, xo = p.woff; end
    t = t + h;

    ro2 = Ron + Rrng*min(max((xo-won)/wspan,0),1);
    if ro2 > RoutMax, RoutMax = ro2; end
    if isnan(tcr) && Rprev < R0min && ro2 >= R0min
        tcr = (t-h) + h*(R0min - Rprev)/max(ro2 - Rprev, eps);
        if opt.stopAtCross, break; end
    end
    Rprev = ro2;

    % ---- input retention, checked on the resistance itself ----
    if held && vin > von
        for i = 1:N
            ri = Ron + Rrng*min(max((x(i)-won)/wspan,0),1);
            if pattern(i) == 1
                if ri > RonH,  held = false; break; end
            else
                if ri < RoffH, held = false; break; end
            end
        end
        if ~held && ~opt.voltageCrit
            disturbed = true;
            if opt.abortOnDisturb, break; end
        end
    end
end

s.tCross = tcr;  s.Etot = e;  s.Ipeak = Ipk;  s.vinMax = vinMax;
s.RoutEnd = Ron + Rrng*min(max((xo-won)/wspan,0),1);
s.RoutMax = RoutMax;  s.inputsHeld = held;  s.disturbed = disturbed;
s.vTouched = vTouched;
% largest operand drift over the evaluation, as a fraction of the
% retention band (opDrift) and, for logic-1 operands, of the write band
% (opDrift1). Trajectories are monotonic, so start-to-end is the maximum.
dR_ohm = abs(x - xStart)/wspan*Rrng;          % drift of each operand in ohm
lvl = pattern(:);
holdW = num.holdFrac*(p.Ron*lvl + p.Roff*(1-lvl));   % retention band width, ohm
s.opDrift = max(dR_ohm./holdW);
if any(lvl == 1), s.opDrift1 = max(dR_ohm(lvl==1))/(num.bandFrac*p.Ron); else, s.opDrift1 = 0; end
end


%% ======================================================================
%  DEVICE MODEL
%% ======================================================================
function dx = dxdt(Vm, x, p)
s = (x - p.won)/(p.woff - p.won);
s = min(max(s,0),1);
fON  = 1 - s^(2*p.pwin);
fOFF = 1 - (s-1)^(2*p.pwin);
if Vm > p.von
    dx = fOFF*smoothGT(Vm, p.von - p.deltav, p.von)*p.kon*((Vm/p.von)-1)^p.alphaon;
elseif Vm < p.voff
    dx = fON*smoothLT(Vm, p.voff, p.voff + p.deltav)*p.koff*((Vm/p.voff)-1)^p.alphaoff;
else
    dx = 0;
end
end

function y = smoothGT(v,vL,vH)
if v <= vL
    y = 0;
elseif v >= vH
    y = 1;
else
    y = smoothstep((v-vL)/(vH-vL));
end
end

function y = smoothLT(v,vL,vH)
if v <= vL
    y = 1;
elseif v >= vH
    y = 0;
else
    y = 1 - smoothstep((v-vL)/(vH-vL));
end
end

function y = smoothstep(z)
z = min(max(z,0),1);
y = z.^2.*(3-2*z);
end

function c = criteria(p, num)
% bands relative to the endpoint
c.R0min  = p.Roff*(1 - num.bandFrac);
c.R1max  = p.Ron *(1 + num.bandFrac);
c.RonH   = p.Ron *(1 + num.holdFrac);
c.RoffH  = p.Roff*(1 - num.holdFrac);
c.vHi    = p.von  - abs(p.von)*num.vMargin;
c.vLo    = p.voff + abs(p.voff)*num.vMargin;
% numerical tolerance on the band checks, in ohm. The previous value,
% 1e-6*(Roff-Ron) ~ 0.2 ohm, is too coarse next to a 1.15 ohm logic-1 band;
% 1e-3 ohm still covers the interpolation error of the crossing instant.
c.resTol = 1e-3;
end


%% ======================================================================
%  SETUP
%% ======================================================================
function g = makeGate(N, V)
g.N = N;  g.V = V;
if N == 1, g.name = 'NOT'; else, g.name = sprintf('NOR%d', N); end
% One representative per class k = 0..N. Within a corner the parallel input
% devices carry identical parameters, so only the number of logic-1 inputs
% is electrically distinguishable and the 2^N truth-table rows collapse to
% N+1 classes of multiplicity nchoosek(N,k). Both pattern loops take
% maxima, so every reported worst case is unchanged by this reduction.
g.pats = zeros(N+1, N);
g.mult = zeros(N+1, 1);
for k = 0:N
    if k > 0, g.pats(k+1, 1:k) = 1; end
    g.mult(k+1) = nchoosek(N, k);
end
end

function CS = buildFamilyCorners(p, FAM, ONMULT, OFFMULT)
CS.q = {};  CS.fam = [];  CS.name = {};  CS.isNom = [];
CS.famTag  = FAM(:,4).';
CS.famName = FAM(:,1).';
CS.nFam = size(FAM,1);
CS.nomIdx = 0;
for f = 1:size(FAM,1)
    fON = FAM{f,2};  fOFF = FAM{f,3};
    for i = 1:numel(ONMULT)
        for j = 1:numel(OFFMULT)
            q = p;
            q.(fON)  = p.(fON) *ONMULT(i);
            q.(fOFF) = p.(fOFF)*OFFMULT(j);
            CS.q{end+1} = q;
            CS.fam(end+1) = f;
            CS.name{end+1} = sprintf('%s x%.2f / %s x%.2f', fON, ONMULT(i), fOFF, OFFMULT(j));
            CS.isNom(end+1) = (ONMULT(i)==1 && OFFMULT(j)==1);
            if CS.isNom(end) && CS.nomIdx==0
                CS.nomIdx = numel(CS.q);
            end
        end
    end
end
end

function CS = subsetCorners(C, sel)
CS.q    = C.q(sel);
CS.name = C.name(sel);
CS.fam  = C.fam(sel);
CS.isNom = C.isNom(sel);
CS.nFam = C.nFam;
CS.famName = C.famName;
CS.famTag  = C.famTag;
CS.nomIdx = find(CS.isNom, 1);
if isempty(CS.nomIdx), CS.nomIdx = 1; end
end

function CS = buildJointCorners(p, JOINT)
nP = size(JOINT,1);
CS.q = {p};  CS.name = {'nominal'};  CS.nomIdx = 1;  CS.isNom = true;
CS.nFam = 0;  CS.fam = 0;
for m = 0:(2^nP - 1)
    q = p;  lbl = '';
    for b = 1:nP
        f = JOINT{b,1};
        if bitget(m,b), mult = JOINT{b,3}; else, mult = JOINT{b,2}; end
        q.(f) = p.(f)*mult;
        lbl = [lbl sprintf('%s x%.2f ', f, mult)]; %#ok<AGROW>
    end
    CS.q{end+1} = q;
    CS.name{end+1} = strtrim(lbl);
    CS.isNom(end+1) = false;
    CS.fam(end+1) = 0;
end
end

function st = pickOptimum(r, cfg)
ok = r.valid;
if any(ok) && cfg.guardFrac > 0
    lo = min(r.V(ok));  hi = max(r.V(ok));
    % same tolerance as printCommonPoint, so both rules select the same grid point
    if hi > lo, ok = ok & (r.V <= hi - cfg.guardFrac*(hi-lo) + 1e-12); end
end
switch lower(cfg.objective)
    case 'energy', obj = r.E;
    case 'edp',    obj = r.EDP;
    case 'delay',  obj = r.T;
    otherwise, error('objective must be energy | edp | delay');
end
obj(~ok) = inf;
[best, k] = min(obj);
if ~isfinite(best)
    st = struct('k',nan,'V',nan,'T',nan,'E',nan,'EDP',nan,'Ipeak',nan, ...
                'rho',nan,'corner','','pat',nan);
    return
end
st.k = k;  st.V = r.V(k);  st.T = r.T(k);  st.E = r.E(k);
st.EDP = r.EDP(k);  st.Ipeak = r.Ipeak(k);  st.rho = r.rho(k);
st.corner = r.CS.name{r.limCorner(k)};
st.pat = r.limPat(k);
end


%% ======================================================================
%  REPORTING
%% ======================================================================
function printGate(r, cfg)
fprintf('\n================================================================\n');
fprintf('%s   (%d corners)\n', r.g.name, numel(r.CS.q));
fprintf('================================================================\n');

if cfg.perFamily
    fprintf('  per-family windows (diagnosis)\n');
    for f = 1:r.CF.nFam
        iv = r.famInterval{f};
        if isempty(iv)
            fprintf('    %-20s EMPTY\n', r.CF.famName{f});
        else
            fprintf('    %-20s [%.3f, %.3f] V\n', r.CF.famName{f}, iv(1,1), iv(end,2));
        end
    end
    if ~isempty(r.famIntervalAll)
        fprintf('    %-20s [%.3f, %.3f] V\n', 'all 36 (shared pulse)', ...
            r.famIntervalAll(1,1), r.famIntervalAll(end,2));
    end
end

if ~any(r.valid)
    fprintf('\n  ALL-CORNER WINDOW IS EMPTY.\n');
    printMechanisms(r);
    return
end

fprintf('\n  all-corner safe interval : [%.4f, %.4f] V\n', ...
    r.interval(1,1), r.interval(end,2));
lo = find(r.valid,1,'first');  hi = find(r.valid,1,'last');
if lo > 1, fprintf('  below %.4f V : %s\n', r.V(lo), r.mech{lo-1}); end
if hi < numel(r.V)
    fprintf('  above %.4f V : %s\n', r.V(hi), r.mech{hi+1});
else
    fprintf('  upper edge not closed inside the sweep\n');
end

s = r.star;
fprintf('\n  >>> OPTIMUM FOR %s\n', r.g.name);
fprintf('        V_app*         = %10.4f V\n',  s.V);
fprintf('        T*             = %10.3f ps\n', s.T*1e12);
fprintf('        E*             = %10.4f fJ\n', s.E*1e15);
fprintf('        E*T            = %10.4g fJ*ps\n', s.EDP*1e15*1e12);
fprintf('        I_peak         = %10.4f mA\n', s.Ipeak*1e3);
fprintf('        T*/T_nominal   = %10.2fx\n', s.rho);
fprintf('        limiting corner: %s\n', s.corner);
if ~isnan(s.pat) && s.pat > 0
    fprintf('        energy-limiting pattern: %s (class k=%d, multiplicity %d)\n', ...
        patStr(r.g.pats(s.pat,:)), sum(r.g.pats(s.pat,:)), r.g.mult(s.pat));
end
if ~isnan(s.interact)
    fprintf('\n        family-set time at the same voltage : %8.3f ps\n', s.Tfamily*1e12);
    fprintf('        tolerance-interaction margin        : %8.2fx  (%+.0f%%)\n', ...
        s.interact, 100*(s.interact-1));
end

if cfg.verbose
    fprintf('\n  %10s %12s %12s %9s\n','V','T[ps]','E[fJ]','rho');
    for k = 1:numel(r.V)
        if ~r.valid(k), continue; end
        fprintf('  %10.4f %12.3f %12.4f %9.2f\n', ...
            r.V(k), r.T(k)*1e12, r.E(k)*1e15, r.rho(k));
    end
end
end

function printMechanisms(r)
u = unique(r.mech(~cellfun(@isempty, r.mech)));
fprintf('  rejection mechanisms across the sweep:\n');
for i = 1:numel(u)
    n = sum(strcmp(r.mech, u{i}));
    v = r.V(strcmp(r.mech, u{i}));
    fprintf('    %-60s %3d pts, V in [%.3f, %.3f]\n', u{i}, n, min(v), max(v));
end
fprintf('  Enlarge the ''Budget'' option before concluding that the device cannot\n');
fprintf('  support the operation.\n');
end

function printSummary(R, cfg)
fprintf('\n\n################################################################\n');
fprintf('SUMMARY -- OPTIMUM PER GATE (objective: %s)\n', cfg.objective);
fprintf('################################################################\n');
fprintf('%-6s %-20s %9s %12s %12s %8s\n', ...
    'gate','safe V_app [V]','V*[V]','T*[ps]','E*[fJ]','rho');
for i = 1:numel(R)
    r = R{i};
    if ~any(r.valid)
        fprintf('%-6s %-20s %9s %12s %12s %8s\n', r.g.name,'EMPTY','-','-','-','-');
    else
        fprintf('%-6s %-20s %9.4f %12.3f %12.4f %8.2f\n', r.g.name, ...
            sprintf('[%.3f, %.3f]', r.interval(1,1), r.interval(end,2)), ...
            r.star.V, r.star.T*1e12, r.star.E*1e15, r.star.rho);
    end
end
fprintf('\ntolerance-interaction margin (joint vs family, at V*)\n');
for i = 1:numel(R)
    r = R{i};
    if any(r.valid) && ~isnan(r.star.interact)
        fprintf('  %-6s family %9.3f ps -> joint %9.3f ps  (%+.0f%%)\n', ...
            r.g.name, r.star.Tfamily*1e12, r.star.T*1e12, 100*(r.star.interact-1));
    end
end
fprintf('################################################################\n');
end

function [Vc, Tc] = printCommonPoint(R, cfg)
% A controller that uses one compute amplitude for every gate needs the
% intersection of the three windows, with the pulse taken as the maximum
% over gates at each voltage.
V = R{1}.V;
ok = true(size(V));
T  = zeros(size(V));
E  = zeros(size(V));
who = repmat({''}, numel(V), 1);
for i = 1:numel(R)
    r = R{i};
    ok = ok & r.valid;
    for k = 1:numel(V)
        if r.valid(k)
            if r.T(k) > T(k), T(k) = r.T(k); who{k} = r.g.name; end
            E(k) = E(k) + r.E(k);      % one of each gate, per compute step
        end
    end
end
T(~ok) = nan;  E(~ok) = nan;
Vc = nan;  Tc = nan;

fprintf('\n################################################################\n');
fprintf('COMMON OPERATING POINT FOR ALL THREE GATES\n');
fprintf('################################################################\n');
if ~any(ok)
    fprintf('  The three windows do not intersect.\n');
    fprintf('################################################################\n');
    return
end
iv = mergeContiguous(V, ok);
fprintf('  common safe interval : [%.4f, %.4f] V\n', iv(1,1), iv(end,2));

switch lower(cfg.objective)
    case 'delay', obj = T;
    case 'edp',   obj = E.*T;
    otherwise,    obj = E;
end
okG = ok;
if cfg.guardFrac > 0 && iv(end,2) > iv(1,1)
    okG = ok & (V <= iv(end,2) - cfg.guardFrac*(iv(end,2)-iv(1,1)) + 1e-12);
end
obj(~okG) = inf;
[~, k] = min(obj);
Vc = V(k);  Tc = T(k);
fprintf('  guard band    : %.0f %% of the window width below the top edge\n', ...
    100*cfg.guardFrac);
fprintf('  V_app*        = %10.4f V\n',  V(k));
fprintf('  T*            = %10.3f ps    (set by %s)\n', T(k)*1e12, who{k});
fprintf('  sum of E*     = %10.4f fJ    (NOT + NOR2 + NOR3, one each)\n', E(k)*1e15);
fprintf('\n  per-gate pulse at this common voltage (energies at each gate''s own\n');
fprintf('  pulse; replay at the common pulse raises NOR2/NOR3 slightly)\n');
for i = 1:numel(R)
    r = R{i};
    fprintf('    %-6s T = %9.3f ps, E = %9.4f fJ\n', ...
        r.g.name, r.T(k)*1e12, r.E(k)*1e15);
end
fprintf('################################################################\n');
end

function [Top, CV] = convergedPulse(R, CJ, sw, num, Vc, Tc, cfg)
% Crossing times at the common voltage with the base step limits and with
% all four limits halved; per corner the Richardson value 2*T_fine - T_base
% removes the first-order error of forward Euler. T_op is the largest
% converged value over gates and corners, rounded up to cfg.topResolution.
% The limiting case is also run with quartered limits to show the order.
numF = num;
numF.dt_max = num.dt_max/2;   numF.dt_min = num.dt_min/2;
numF.slewFrac = num.slewFrac/2;  numF.tauFrac = num.tauFrac/2;
numQ = numF;
numQ.dt_max = num.dt_max/4;   numQ.dt_min = num.dt_min/4;
numQ.slewFrac = num.slewFrac/4;  numQ.tauFrac = num.tauFrac/4;

nC = numel(CJ.q);
CV = struct('gate',{},'Tbase',{},'Tfine',{},'Tconv',{},'corner',{},'ic',{});
fprintf('\n################################################################\n');
fprintf('CONVERGED OPERATING PULSE  (V = %.4f V)\n', Vc);
fprintf('################################################################\n');
fprintf('  %-5s %14s %14s %14s   limiting corner\n', 'gate', 'T base [ps]', ...
        'T fine [ps]', 'T conv [ps]');
for i = 1:numel(R)
    g = R{i}.g;
    tb = nan(nC,1);  tf = nan(nC,1);
    parfor c = 1:nC
        q = CJ.q{c};
        tb(c) = minDuration(g, q, sw, num,  Vc);
        tf(c) = minDuration(g, q, sw, numF, Vc);
    end
    tc = 2*tf - tb;
    [tcMax, ic] = max(tc);
    st = struct('gate', g.name, 'Tbase', max(tb), 'Tfine', max(tf), ...
                'Tconv', tcMax, 'corner', CJ.name{ic}, 'ic', ic);
    CV(end+1) = st; %#ok<AGROW>
    fprintf('  %-5s %14.4f %14.4f %14.4f   %s\n', g.name, st.Tbase*1e12, ...
            st.Tfine*1e12, st.Tconv*1e12, st.corner);
end
[TconvMax, ig] = max([CV.Tconv]);
Top = ceil(TconvMax/cfg.topResolution - 1e-9)*cfg.topResolution;

% order check on the limiting case
gL = R{ig}.g;  qL = CJ.q{CV(ig).ic};
t1 = minDuration(gL, qL, sw, num,  Vc);
t2 = minDuration(gL, qL, sw, numF, Vc);
t4 = minDuration(gL, qL, sw, numQ, Vc);
fprintf('\n  order check, %s at the limiting corner:\n', gL.name);
fprintf('    base  %.4f ps | 1/2 %.4f ps | 1/4 %.4f ps\n', t1*1e12, t2*1e12, t4*1e12);
fprintf('    successive differences %.2f fs and %.2f fs (ratio %.2f; 2.00 = first order)\n', ...
        (t2-t1)*1e15, (t4-t2)*1e15, (t2-t1)/(t4-t2));
fprintf('    Richardson from base/half : %.4f ps, from half/quarter : %.4f ps\n', ...
        (2*t2-t1)*1e12, (2*t4-t2)*1e12);
fprintf('\n  T* (base step limits)   = %10.4f ps\n', Tc*1e12);
fprintf('  T* converged            = %10.4f ps  (set by %s)\n', TconvMax*1e12, CV(ig).gate);
fprintf('  T_op (rounded up to %.2g ps) = %8.4f ps  <-- use this value in all\n', ...
        cfg.topResolution*1e12, Top*1e12);
fprintf('                                     downstream scripts (comp.T etc.)\n');
fprintf('################################################################\n');
end

function DR = reportOperandDrift(R, CJ, sw, num, Vc, Tc)
% Replays every gate, joint corner and pattern at the common point (Vc, Tc)
% and reports the largest operand drift. For the band-consistency argument
% a stored operand must stay inside its band between uses: logic-1
% operands must not move (opDrift1 ~ 0), and the logic-0 drift per use
% times the number of uses in a schedule must stay below the retention
% band (opDrift < 1/nUses).
fprintf('\n################################################################\n');
fprintf('OPERAND DRIFT AT THE COMMON POINT  (V = %.4f V, T = %.3f ps)\n', Vc, Tc*1e12);
fprintf('################################################################\n');
DR = struct('gate',{},'maxDrift',{},'maxDrift1',{},'corner',{});
for i = 1:numel(R)
    g = R{i}.g;  nC = numel(CJ.q);
    d0 = zeros(nC,1);  d1 = zeros(nC,1);
    parfor c = 1:nC
        q = CJ.q{c};  crit = criteria(q, num);
        opt = struct('stopAtCross',false,'abortOnDisturb',false, ...
                     'voltageCrit',num.voltageCrit,'x1off',num.x1off,'x0off',0);
        a = 0;  b = 0;
        for ip = 1:size(g.pats,1)
            if any(g.pats(ip,:)), xl = 0; else, xl = num.x0offHold; end
            for x0 = xl
                opt2 = opt;  opt2.x0off = x0;
                s = runGate(g.N, q, sw, num, Vc, g.pats(ip,:), Tc, crit, opt2);
                a = max(a, s.opDrift);  b = max(b, s.opDrift1);
            end
        end
        d0(c) = a;  d1(c) = b;
    end
    [m0, c0] = max(d0);
    st.gate = g.name;  st.maxDrift = m0;  st.maxDrift1 = max(d1);  st.corner = CJ.name{c0};
    DR(end+1) = st; %#ok<AGROW>
    fprintf('  %-5s max operand drift %.3e of the retention band (%s)\n', g.name, m0, CJ.name{c0});
    fprintf('        max logic-1 operand drift %.3e of the write band\n', st.maxDrift1);
end
fprintf('################################################################\n');
end

function s = patStr(pat)
s = sprintf('%d', pat);
end


%% ======================================================================
%  PLOTS
%% ======================================================================
function fig = plotAll(R, cfg)
% Paper figure in the original layout: robust pulse, valid map and
% worst-case energy for NOT, NOR2 and NOR3. Panel letters (a)-(i) are
% part of the titles, so tiledlayout reserves space for them.
if nargin < 2, cfg = struct(); end
if ~isfield(cfg,'figWidth'),    cfg.figWidth    = 17.0; end
if ~isfield(cfg,'figHeight'),   cfg.figHeight   = 12.0; end
if ~isfield(cfg,'legendBelow'), cfg.legendBelow = true; end

n  = numel(R);
L  = 'abcdefghi';
fn = 'Times New Roman';  fs = 8;

fig = figure('Color','w','Units','centimeters','WindowStyle','normal', ...
             'Position',[2 2 cfg.figWidth cfg.figHeight]);
tiledlayout(3, n, 'TileSpacing','compact','Padding','compact');

% ---- row 1: robust pulse -------------------------------------------------
for i = 1:n
    r = R{i};
    ax = nexttile(i); hold(ax,'on'); grid(ax,'on');
    plot(ax, r.V, r.T*1e12,    'k-o','LineWidth',1.8,'MarkerSize',3, ...
         'MarkerFaceColor','k');
    plot(ax, r.V, r.famT*1e12, 'r-', 'LineWidth',1.3);
    plot(ax, r.V, r.Tnom*1e12, 'b--','LineWidth',1.2);
    if ~isnan(r.star.V)
        xline(ax, r.star.V, 'g-', 'LineWidth',1.5, 'HandleVisibility','off');
    end
    set(ax,'YScale','log');
    xlabel(ax,'V_{app} (V)');  ylabel(ax,'T (ps)');
    title(ax, sprintf('(%c) %s: robust pulse', L(i), r.g.name));
    if i == 1
        legend(ax, {'joint corners','family corners','nominal'}, ...
               'Location','southwest');
    end
    styleAx(ax, fn, fs);
end

% ---- row 2: valid map ----------------------------------------------------
for i = 1:n
    r = R{i};
    ax = nexttile(n+i); hold(ax,'on'); grid(ax,'on');
    for f = 1:r.CF.nFam
        stairs(ax, r.V, double(r.famOK(:,f)) + 0.06*(f-1), 'LineWidth',1.2, ...
               'DisplayName', r.CF.famName{f});
    end
    stairs(ax, r.V, double(r.valid) - 0.06, 'k-', 'LineWidth',2.2, ...
           'DisplayName','joint');
    ylim(ax,[-0.2 1.4]);  yticks(ax,[0 1]);  yticklabels(ax,{'inv','valid'});
    xlabel(ax,'V_{app} (V)');
    title(ax, sprintf('(%c) %s: valid map', L(n+i), r.g.name));
    if i == 1
        lgd = legend(ax, 'Interpreter','none');
        if cfg.legendBelow
            lgd.Orientation = 'horizontal';
            lgd.Layout.Tile = 'south';
        else
            lgd.Location = 'south';
        end
    end
    styleAx(ax, fn, fs);
end

% ---- row 3: worst-case energy at the joint pulse --------------------------
for i = 1:n
    r = R{i};
    ax = nexttile(2*n+i); hold(ax,'on'); grid(ax,'on');
    plot(ax, r.V, r.E*1e15, 'r-o','LineWidth',1.8,'MarkerSize',3, ...
         'MarkerFaceColor','r');
    if ~isnan(r.star.V)
        xline(ax, r.star.V, 'g-', 'LineWidth',1.5, 'HandleVisibility','off');
    end
    set(ax,'YScale','log');
    xlabel(ax,'V_{app} (V)');  ylabel(ax,'E_{worst} (fJ)');
    title(ax, sprintf('(%c) %s: worst-case energy', L(2*n+i), r.g.name));
    styleAx(ax, fn, fs);
end
end

function styleAx(ax, fn, fs)
set(ax,'FontName',fn,'FontSize',fs,'Box','on','LineWidth',0.6);
ax.Title.FontSize = fs + 1;
ax.Title.FontWeight = 'bold';
end


%% ======================================================================
%  HELPERS
%% ======================================================================
function m = disturbMsg(voltageCrit)
if voltageCrit
    m = 'input effective voltage reached the switching threshold';
else
    m = 'input resistance left its retention band';
end
end

function iv = mergeContiguous(V, valid)
iv = zeros(0,2);
k = 1; n = numel(V);
while k <= n
    if valid(k)
        j = k;
        while j < n && valid(j+1), j = j+1; end
        iv(end+1,:) = [V(k), V(j)]; %#ok<AGROW>
        k = j+1;
    else
        k = k+1;
    end
end
end

