function R = table10_profiles(profile)
%TABLE10_PROFILES  Joint-corner analysis of the ferroelectric and the
%TEAM-fit VTEAM profiles (Table 10 of the article).
%
%   table10_profiles('ferroelectric')
%   table10_profiles('team')
%
%   For each gate (NOT, NOR2, NOR3) the function reports the all-corner
%   safe interval of the compute voltage, the optimum operating point
%   (V*, T*, E*), the limiting corner, the mechanism that closes each edge
%   of the window, the ratio T*/T_nom and the ratio of the joint-corner
%   pulse to the paired-family pulse. It finishes with the common
%   operating point of the three gates.
%
%   The two profiles are taken from Kvatinsky et al., IEEE TCAS-II 62(8),
%   786-790 (2015), Tables I and II, with the thresholds written in the
%   sign convention of this work (von > 0 drives the device to Ron). The
%   tolerances, the voltage guard-band rule and the solver are those of
%   the reference profile. As stated in the caption of Table 10, the
%   acceptance bands are fractions of the span Roff - Ron and the operands
%   start at ideal states; for the reference profile these criteria give
%   the same window as the endpoint-referenced bands.
%
%   CORNER SETS
%    FAMILY : four VTEAM parameter families, each perturbed as a pair
%             (ON +/-15 %, OFF +/-30 %), 3 x 3 per family = 36 corners,
%             used to identify the dominant parameters.
%    JOINT  : all eight parameters at their extremes simultaneously,
%             2^8 + nominal = 257 corners; this set defines the window.
%   kon and alphaon cannot act on this circuit (the output switches in the
%   RESET direction, and an input that reaches von is rejected), but they
%   are swept so that the window does not rest on that argument.
%   cfg.pruneInertParams = true drops them (65 corners) and must give the
%   same numbers.
%
%   Fixed points (no state moves) are integrated in closed form, and the
%   joint sweep is restricted to the bracket of the family sweep, because
%   adding corners can only shrink the admitted set.
%
%   Results are saved to table10_<profile>/corner_results.mat.

if nargin < 1, profile = 'ferroelectric'; end
profile = lower(profile);

close all;

%% ------------------------------------------------------------------ %%
%  CONFIGURATION
%% ------------------------------------------------------------------ %%

cfg.cornerMode = 'joint';    % 'joint' (design answer) | 'family' (diagnosis)
cfg.objective  = 'energy';   % 'energy' | 'edp' | 'delay'
cfg.guardFrac  = 0.15;       % fraction of the window width kept below the top edge
cfg.bracketPad = 2;          % extra grid points kept around the family bracket
% How the input-retention requirement is enforced:
%   'resistance' : inputs may be driven above von, but their resistance
%                  must stay inside num.holdFrac of its logic level. This
%                  is the physical requirement -- the stored state must
%                  survive the operation.
%   'voltage'    : the effective input voltage may never reach von. A
%                  strictly stronger proxy (below von the VTEAM derivative
%                  is exactly zero, so the state cannot move at all), and
%                  therefore a more conservative upper window edge: a
%                  corner that touches the threshold for an instant is
%                  rejected even though its resistance has not measurably
%                  shifted.
cfg.inputCriterion   = 'resistance';
cfg.pruneInertParams = false;  % true -> hold kon and alphaon nominal (65 corners)
cfg.perFamily  = true;
cfg.makePlots  = true;
cfg.verbose    = false;

% ---- device profile, compute budget and voltage grid ----
switch profile
    case 'ferroelectric'            % Kvatinsky et al. 2015, Table I
        p.Ron  = 1.5e5;    p.Roff = 5.0e7;
        p.von  =  5.70;    p.voff = -1.40;
        p.alphaon = 5;     p.alphaoff = 5;
        p.kon = -30;       p.koff = 1e-4;
        p.won = 0;         p.woff = 10e-9;
        budget = 10e-3;
        Vsweep = linspace(4.00, 5.00, 41).';
    case 'team'                     % Kvatinsky et al. 2015, Table II
        p.Ron  = 50;       p.Roff = 1e3;
        p.von  =  0.20;    p.voff = -0.02;
        p.alphaon = 3;     p.alphaoff = 1;
        p.kon = -10;       p.koff = 5e-4;
        p.won = 0;         p.woff = 3e-9;
        budget = 10e-6;
        Vsweep = linspace(0.03, 0.19, 13).';
    otherwise
        error('table10_profiles: profile must be ''ferroelectric'' or ''team''.');
end
p.deltav = 0.1;    p.pwin = 10;     % deltav has no effect: see dxdt

fprintf('\nprofile           : %s\n', profile);
fprintf('output-hold indicator n*Ron/Roff*von/|voff| : %.3f (n=1)  %.3f (n=3)\n', ...
    p.Ron/p.Roff*p.von/abs(p.voff), 3*p.Ron/p.Roff*p.von/abs(p.voff));

% ---- switches ----
sw.Ron_on = 2;    sw.nSwitch = 2;

% ---- numerics and logic criteria ----
num.budget    = budget;  % compute budget: a gate not finished by this fails
% Step ceiling. This is a safety net, not the accuracy bound: the step is
% already limited to slewFrac of the state range and to tauFrac of the
% remaining distance to the destination rail, and the crossing instant is
% interpolated, so the reported time does not depend on it to first order.
% Its only effect is on solves that move slowly without finishing, where
% the slew bound is loose and the ceiling alone sets the step count. At
% budget/2e4 those cost 20000 steps each and dominate a sweep whose window
% is narrow. At budget/500 they cost 500, while every completing solve is
% unaffected because the slew bound binds there instead. Verify after any
% change by re-running the nominal profile: the window must stay
% [1.16, 1.32] V and T* must stay 6507.088 ps.
num.dt_max    = num.budget/500;
num.dt_min    = num.budget/1e12;
num.slewFrac  = 0.01;
num.tauFrac   = 0.05;
num.bandFrac  = 1e-3;    % output logic band, fraction of (Roff - Ron)
num.holdFrac  = 1e-2;    % input retention band
num.vMargin   = 1e-3;    % margin inside the VTEAM threshold window

num.voltageCrit = strcmpi(cfg.inputCriterion,'voltage');

% ---- corner families (diagnosis) ----
FAM = { 'ron_roff',         'Ron',     'Roff',     'R_{on} x R_{off}'
        'von_voff',         'von',     'voff',     'v_{on} x v_{off}'
        'kon_koff',         'kon',     'koff',     'k_{on} x k_{off}'
        'alphaon_alphaoff', 'alphaon', 'alphaoff', '\alpha_{on} x \alpha_{off}' };
ONMULT  = [0.85 1.00 1.15];
OFFMULT = [0.70 1.00 1.30];
tScript = tic;
% ---- parameters swept jointly, with their extreme multipliers ----
JOINT = { 'Ron',      0.85, 1.15
          'Roff',     0.70, 1.30
          'von',      0.85, 1.15
          'voff',     0.70, 1.30
          'kon',      0.85, 1.15
          'koff',     0.70, 1.30
          'alphaon',  0.85, 1.15
          'alphaoff', 0.70, 1.30 };

INERT = {'kon','alphaon'};    % provably without effect; see the header note
if cfg.pruneInertParams
    JOINT = JOINT(~ismember(JOINT(:,1), INERT), :);
end

% ---- gates ----
FANINS = [1 2 3];

%% ------------------------------------------------------------------ %%
%  BUILD THE CORNER SETS
%% ------------------------------------------------------------------ %%

CF = buildFamilyCorners(p, FAM, ONMULT, OFFMULT);
CJ = buildJointCorners(p, JOINT);
fprintf('\nfamily corner set : %d corners (diagnosis)\n', numel(CF.q));
fprintf('joint  corner set : 2^%d + nominal = %d corners (design answer)\n', ...
    size(JOINT,1), numel(CJ.q));
fprintf('compute budget    : %.2f ns\n', num.budget*1e9);

%% ------------------------------------------------------------------ %%
%  RUN EVERY GATE
%% ------------------------------------------------------------------ %%

R = cell(numel(FANINS),1);
for i = 1:numel(FANINS)
    g = makeGate(FANINS(i), Vsweep);
    fprintf('\nrunning %s ...\n', g.name);
    R{i} = analyseGate(g, CF, CJ, sw, num, cfg);
    printGate(R{i}, cfg);
end

printSummary(R, cfg);
printCommonPoint(R, cfg);
if cfg.makePlots, plotAll(R); end

outDir = fullfile(pwd, ['table10_' profile]);
if ~exist(outDir, 'dir')
    mkdir(outDir);
end

outFile = fullfile(outDir, 'corner_results.mat');

save(outFile, 'R', 'p', 'cfg', 'num', 'sw', 'CF', 'CJ', ...
    'Vsweep', '-v7');

fprintf('\nresults: %s\n', outFile);

% Upper bound on the work: every gate, amplitude, corner and pattern, over
% the two passes (crossing time, then re-validation at the common guard
% time). The family bracket and the early exits on a disturbed or timed-out
% point cut the realised count well below this.
nSolveUB = 0;
for i = 1:numel(FANINS)
    nSolveUB = nSolveUB + 2 * numel(Vsweep) ...
             * (numel(CJ.q) + numel(CF.q)) * (FANINS(i) + 1);
end
fprintf('\n---------------------------------------------------------------\n');
fprintf(' gate solves : %d at most (%d amplitudes x %d corners x %d\n', ...
    nSolveUB, numel(Vsweep), numel(CJ.q) + numel(CF.q), ...
    sum(FANINS + 1));
fprintf('               pattern classes x 2 passes)\n');
fprintf(' wall-clock  : %.1f s (%.2f min)\n', toc(tScript), toc(tScript)/60);
fprintf('---------------------------------------------------------------\n');
end

%% ======================================================================
%  ONE GATE
%% ======================================================================
function out = analyseGate(g, CF, CJ, sw, num, cfg)

% ---- stage A: cheap family sweep over the whole range ----
A = sweepSet(g, CF, sw, num);

out.g = g;  out.V = g.V;  out.CF = CF;
% Each family's window is a full sweep of that family's nine corners, with
% the same admission rule as everywhere else. It is NOT derived from the
% crossing times alone: minDuration only exercises the switching patterns,
% whose inputs sit at Ron and therefore see roughly half the applied
% voltage, so the all-zero hold pattern -- which is what actually disturbs
% the inputs -- would never be tested and every family would appear valid
% across the whole sweep.
out.famOK = false(numel(g.V), CF.nFam);
out.famInterval = cell(CF.nFam,1);
for f = 1:CF.nFam
    Af = sweepSet(g, subsetCorners(CF, CF.fam == f), sw, num);
    out.famOK(:,f) = Af.valid;
    out.famInterval{f} = mergeContiguous(g.V, Af.valid);
end
out.famT = A.T;
out.famIntervalAll = mergeContiguous(g.V, A.valid);

% ---- stage B: joint corners inside the family bracket ----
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

       % The corners of a voltage are independent and this loop has no early
    % exit, so it parallelises cleanly. Sliced into local arrays first,
    % because parfor cannot write into a two-dimensional slice.
    tcCol  = nan(nC,1);
    whyCol = repmat({''}, nC, 1);
    parfor c = 1:nC
        [tcCol(c), whyCol{c}] = minDuration(g, CS.q{c}, sw, num, V);
    end
    S.tc(:,k) = tcCol;
    why = whyCol;

    if any(isnan(S.tc(:,k)))
        bad = find(isnan(S.tc(:,k)), 1);
        S.mech{k} = sprintf('%s [%s]', why{bad}, CS.name{bad});
        continue
    end

    [Tk, S.limCorner(k)] = max(S.tc(:,k));
    S.Tnom(k) = S.tc(CS.nomIdx, k);

    okAll = true;  Ek = 0;  Ik = 0;  lp = 0;
    for c = 1:nC
        [ok, e, ipk, ip, msg] = validateAndEnergy(g, CS.q{c}, sw, num, V, Tk);
        if ~ok
            okAll = false;
            S.mech{k} = sprintf('%s [%s]', msg, CS.name{c});
            break
        end
        if e > Ek, Ek = e; lp = ip; end
        Ik = max(Ik, ipk);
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
for ip = 1:size(g.pats,1)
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


%% ======================================================================
%  SOLVER : N inputs in parallel, in series with the output memristor.
%  Inputs see +v_in (SET direction), the output sees -v_out (RESET).
%  The output starts at logic-1 (Ron) and must reach logic-0.
%% ======================================================================
function s = runGate(N, p, sw, num, Vapp, pattern, Tstop, crit, opt)
%  Speed notes. The inner loop is executed millions of times, so it is
%  written without arrayfun or anonymous handles: both allocate and
%  dispatch on every step and dominate the runtime at this fan-in. memR
%  is inlined for the same reason. Three exact early exits are used:
%    - a fixed point (no state moves) is integrated in closed form,
%    - pass 1 stops at the crossing, since the tail carries no information
%      it needs and would otherwise be stepped out to the full budget,
%    - a disturbed point aborts immediately, since it is rejected anyway.
%  None of these changes any reported value.

Ron = p.Ron;  Rrng = p.Roff - p.Ron;
won = p.won;  wspan = p.woff - p.won;
von = p.von;

x  = zeros(N,1);
r  = zeros(N,1);
dx = zeros(N,1);
for i = 1:N
    if pattern(i) == 1, x(i) = p.won; else, x(i) = p.woff; end
end
xo = p.won;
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

    % ---- derivatives. Inputs are motionless unless vin exceeds von, so
    %      the common case skips N calls entirely. ----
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

    % ---- input retention, checked on the resistance itself.
    %      Below von the VTEAM derivative is exactly zero, so the inputs
    %      cannot have moved and the test is skipped rather than assumed.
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

function Rm = memR(x,p)
s = (x - p.won)/(p.woff - p.won);
s = min(max(s,0),1);
Rm = p.Ron + (p.Roff - p.Ron)*s;
end

function c = criteria(p, num)
rng = p.Roff - p.Ron;
c.R0min  = p.Roff - num.bandFrac*rng;
c.R1max  = p.Ron  + num.bandFrac*rng;
c.RonH   = p.Ron  + num.holdFrac*rng;
c.RoffH  = p.Roff - num.holdFrac*rng;
c.vHi    = p.von  - abs(p.von)*num.vMargin;
c.vLo    = p.voff + abs(p.voff)*num.vMargin;
c.resTol = max(1e-6, 1e-6*rng);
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
% N+1 classes of multiplicity nchoosek(N,k). This is the reduction already
% argued for the energy; applying it to the sweep itself leaves every
% reported worst case unchanged, because both pattern loops take maxima
% and neither weights by multiplicity. Patterns 14 -> 9 over the three
% gates, so the sweep does about 1.56x less work.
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
    if hi > lo, ok = ok & (r.V <= hi - cfg.guardFrac*(hi-lo)); end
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
        fprintf('    %-20s [%.3f, %.3f] V\n', 'all 36 (family)', ...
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
fprintf('  Enlarge num.budget before concluding that the device cannot\n');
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

function printCommonPoint(R, cfg)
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
obj(~ok) = inf;
[~, k] = min(obj);
fprintf('  V_app*        = %10.4f V\n',  V(k));
fprintf('  T*            = %10.3f ps    (set by %s)\n', T(k)*1e12, who{k});
fprintf('  sum of E*     = %10.4f fJ    (NOT + NOR2 + NOR3, one each)\n', E(k)*1e15);
fprintf('\n  per-gate pulse at this common voltage\n');
for i = 1:numel(R)
    r = R{i};
    fprintf('    %-6s T = %9.3f ps, E = %9.4f fJ\n', ...
        r.g.name, r.T(k)*1e12, r.E(k)*1e15);
end
fprintf('################################################################\n');
end

function s = patStr(pat)
s = sprintf('%d', pat);
end


%% ======================================================================
%  PLOTS
%% ======================================================================
function plotAll(R)
n = numel(R);
figure('Position',[60 60 1350 720]);
tl = tiledlayout(3, n, 'TileSpacing','compact','Padding','compact');

for i = 1:n
    r = R{i};
    nexttile(i); hold on; grid on
    plot(r.V, r.T*1e12,      'k-o','LineWidth',1.8,'MarkerSize',3);
    plot(r.V, r.famT*1e12,   'r-', 'LineWidth',1.3);
    plot(r.V, r.Tnom*1e12,   'b--','LineWidth',1.2);
    if ~isnan(r.star.V), xline(r.star.V,'g-','LineWidth',1.5); end
    set(gca,'YScale','log'); xlabel('V_{app} (V)'); ylabel('T (ps)');
    title(sprintf('%s: robust pulse', r.g.name));
    if i == 1
        legend({'joint corners','family corners','nominal'},'Location','best');
    end
end

for i = 1:n
    r = R{i};
    nexttile(n+i); hold on; grid on
    for f = 1:r.CF.nFam
        stairs(r.V, double(r.famOK(:,f)) + 0.06*(f-1), 'LineWidth',1.2, ...
            'DisplayName', r.CF.famName{f});
    end
    stairs(r.V, double(r.valid) - 0.06, 'k-','LineWidth',2.2,'DisplayName','joint');
    ylim([-0.2 1.4]); yticks([0 1]); yticklabels({'inv','valid'});
    xlabel('V_{app} (V)'); title(sprintf('%s: valid map', r.g.name));
    if i == 1, legend('Location','south','Interpreter','none'); end
end

for i = 1:n
    r = R{i};
    nexttile(2*n+i); hold on; grid on
    plot(r.V, r.E*1e15, 'r-o','LineWidth',1.8,'MarkerSize',3);
    if ~isnan(r.star.V), xline(r.star.V,'g-','LineWidth',1.5); end
    set(gca,'YScale','log'); xlabel('V_{app} (V)'); ylabel('E_{worst} (fJ)');
    title(sprintf('%s: worst-case energy', r.g.name));
end

title(tl,'MAGIC logic gates: corner analysis and operating-point selection');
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