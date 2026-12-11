%% =======================================================================
%  magic_gate_mismatch_mc.m
%  SAFE-VTEAM: WITHIN-GATE MISMATCH
%
%  The corner analysis assigns ONE parameter vector to every memristor of a
%  gate (common-mode / global variation). This script gives every device
%  its own VTEAM vector:
%
%      theta_{i,d} = theta_{i,nom} * (1 + s_g,i * z_g,i) * (1 + s_l,i * z_l,i,d)
%
%  z_g : global (die/execution) component, shared by all devices of a gate
%  z_l : local (device-to-device) mismatch, independent per device
%  Both are standard normals truncated at +-cfg.truncSigma.
%  s_g = paper's parent sigmas (ON 0.05, OFF 0.10); s_l = cfg.localScale*s_g.
%
%  Because the devices differ, the 2^N input permutations are no longer
%  electrically equivalent, so ALL 2^N patterns are simulated (no k-class
%  reduction).
%
%  MODES
%   'fixedpoint' : validate (V*, T*) for Ns samples per localScale; reports
%                  failures + Clopper-Pearson bound, CONTINUOUS margins
%                  (timing ratio t_req/T*, retention margin, output-hold
%                  margin) and energy statistics.
%   'window'     : for a fixed sample set (common random numbers) sweeps V,
%                  takes T*(V) = max over samples/patterns of the switching
%                  time, replays at T*(V), and reports the sampled window.
%
%  Device bands are evaluated with each device's OWN Ron/Roff (same rule as
%  the paper). Inputs see v>=0 and the output v<=0, so every device follows
%  a single VTEAM branch and its resistance is monotonic over the pulse.
%% =======================================================================
clear; clc;

cfg.mode       = 'fixedpoint';        % 'fixedpoint' | 'window'
cfg.fanins     = [1 2 3];             % NOT, NOR2, NOR3
cfg.localScale = [0 0.25 0.5 1.0];    % s_l / s_g  (0 = paper's global-only MC)
cfg.globalOn   = true;                % false -> local mismatch only
cfg.truncSigma = 3;
cfg.Ns         = 1e4;                 % samples per (gate, localScale) in fixedpoint
cfg.NsWindow   = 2000;                % samples per localScale in window mode
cfg.seed       = 2026;
cfg.V0         = 1.28;                % fixed operating point
cfg.Tpulse     = 6.5076e-9;           % T_op, converged (replace with the gate-run T_op)
cfg.Vgrid      = (1.10:0.02:1.40).';  % window mode
cfg.alpha      = 0.05;                % one-sided confidence level complement
cfg.useParallel = true;
cfg.outDir     = fileparts(mfilename('fullpath'));
if isempty(cfg.outDir), cfg.outDir = pwd; end
cfg.resultFile = fullfile(cfg.outDir, sprintf('mismatch_mc_%s.mat', cfg.mode));

% ---- nominal device (identical to magic_logic_corner_analysis.m) ----
p.Ron = 1e3;      p.Roff = 300e3;
p.von = 1.5;      p.voff = -0.3;
p.alphaon = 4;    p.alphaoff = 4;
p.kon = -216.2;   p.koff = 0.091;
p.won = 0;        p.woff = 3e-9;
p.deltav = 0.1;   p.pwin = 10;

sw.Ron_on = 2;    sw.nSwitch = 2;

num.budget   = 10e-9;
num.dt_max   = 0.5e-12;
num.dt_min   = 1e-16;
num.slewFrac = 0.01;
num.tauFrac  = 0.05;
num.bandFrac = 1e-3;     % write band, fraction of the target endpoint
num.holdFrac = 1e-2;     % retention band, fraction of the stored endpoint

PNAME = {'Ron','Roff','von','voff','kon','koff','alphaon','alphaoff'};
SGLOB = [0.05 0.10 0.05 0.10 0.05 0.10 0.05 0.10];

if cfg.useParallel
    try, if isempty(gcp('nocreate')), parpool; end
    catch, end
end

tAll = tic;
switch lower(cfg.mode)
    case 'fixedpoint', R = runFixedPoint(cfg, p, sw, num, PNAME, SGLOB);
    case 'window',     R = runWindow(cfg, p, sw, num, PNAME, SGLOB);
    otherwise, error('unknown mode');
end
save(cfg.resultFile, 'R', 'cfg', 'p', 'sw', 'num', 'PNAME', 'SGLOB', '-v7');
fprintf('\nsaved %s   (%.1f min)\n', cfg.resultFile, toc(tAll)/60);


%% =======================================================================
%  FIXED-POINT VALIDATION
%% =======================================================================
function R = runFixedPoint(cfg, p, sw, num, PNAME, SGLOB)
nL = numel(cfg.localScale);  nG = numel(cfg.fanins);
R = struct([]);
for gi = 1:nG
    N = cfg.fanins(gi);
    pats = allPatterns(N);
    for li = 1:nL
        % same seed for every gate -> common global draws across gates
        rng(cfg.seed + 1000*li, 'twister');
        [ZG, ZL] = drawZ(cfg.Ns, N+1, numel(PNAME), cfg.truncSigma);
        sl = cfg.localScale(li) * SGLOB;
        sg = SGLOB * double(cfg.globalOn);

        ok = false(cfg.Ns,1);  why = zeros(cfg.Ns,1);
        tReq = nan(cfg.Ns,1);  Ew = nan(cfg.Ns,1);  Em = nan(cfg.Ns,1);
        mRet = nan(cfg.Ns,1);  mHold = nan(cfg.Ns,1); permSpread = nan(cfg.Ns,1);
        Ipk = nan(cfg.Ns,1);
        V0 = cfg.V0;  T = cfg.Tpulse;
        parfor s = 1:cfg.Ns
            P = devParams(p, PNAME, sg, sl, ZG(s,:), squeeze(ZL(s,:,:)), N);
            r = evalSample(N, P, sw, num, V0, T, pats);
            ok(s) = r.ok;  why(s) = r.why;  tReq(s) = r.tReq;
            Ew(s) = r.Eworst;  Em(s) = r.Emean;  mRet(s) = r.mRet;
            mHold(s) = r.mHold;  permSpread(s) = r.permSpread;  Ipk(s) = r.Ipk;
        end

        k = sum(~ok);
        st.gate = gateName(N);  st.localScale = cfg.localScale(li);
        st.Ns = cfg.Ns;  st.nFail = k;
        st.failByMech = accumarray(why(why>0), 1, [4 1]).';
        st.pUpper = cpUpper(k, cfg.Ns, cfg.alpha);
        st.tRatio = tReq / T;                        % <1 means switching done in time
        st.tRatioMax = max(st.tRatio);
        st.tRatioP999 = prctileNR(st.tRatio, 99.9);
        st.mRetMin = min(mRet);   st.mHoldMin = min(mHold);
        st.EwMean = mean(Ew(ok)); st.EwCV = 100*std(Ew(ok))/mean(Ew(ok));
        st.EwP999 = prctileNR(Ew(ok), 99.9);  st.EwMax = max(Ew(ok));
        st.EmMean = mean(Em(ok));
        st.IpkMax = max(Ipk);
        st.permSpreadMax = max(permSpread);          % max rel. spread of t_cross within a k-class
        st.raw = struct('ok',ok,'why',why,'tReq',tReq,'Ew',Ew,'Em',Em, ...
                        'mRet',mRet,'mHold',mHold,'permSpread',permSpread);
        R = [R st]; %#ok<AGROW>
        printFixed(st);
    end
end
end


%% =======================================================================
%  WINDOW SWEEP (common random numbers across voltages)
%% =======================================================================
function R = runWindow(cfg, p, sw, num, PNAME, SGLOB)
R = struct([]);
for gi = 1:numel(cfg.fanins)
    N = cfg.fanins(gi);  pats = allPatterns(N);
    for li = 1:numel(cfg.localScale)
        rng(cfg.seed + 1000*li, 'twister');
        [ZG, ZL] = drawZ(cfg.NsWindow, N+1, numel(PNAME), cfg.truncSigma);
        sl = cfg.localScale(li)*SGLOB;  sg = SGLOB*double(cfg.globalOn);
        Ps = cell(cfg.NsWindow,1);
        for s = 1:cfg.NsWindow
            Ps{s} = devParams(p, PNAME, sg, sl, ZG(s,:), squeeze(ZL(s,:,:)), N);
        end
        nV = numel(cfg.Vgrid);
        Tst = nan(nV,1);  valid = false(nV,1);  Ew = nan(nV,1);  mech = cell(nV,1);
        for kv = 1:nV
            V = cfg.Vgrid(kv);
            tc = nan(cfg.NsWindow,1);
            parfor s = 1:cfg.NsWindow
                tc(s) = reqTime(N, Ps{s}, sw, num, V, pats);
            end
            if any(isnan(tc)), mech{kv} = 'switch timeout / disturb'; continue; end
            Tst(kv) = max(tc);
            okS = false(cfg.NsWindow,1);  eS = zeros(cfg.NsWindow,1);  wy = zeros(cfg.NsWindow,1);
            Tk = Tst(kv);
            parfor s = 1:cfg.NsWindow
                r = evalSample(N, Ps{s}, sw, num, V, Tk, pats);
                okS(s) = r.ok;  eS(s) = r.Eworst;  wy(s) = r.why;
            end
            valid(kv) = all(okS);
            if valid(kv), Ew(kv) = max(eS);
            else, mech{kv} = mechName(wy(find(~okS,1))); end
        end
        st.gate = gateName(N);  st.localScale = cfg.localScale(li);
        st.V = cfg.Vgrid;  st.T = Tst;  st.valid = valid;  st.E = Ew;  st.mech = mech;
        iv = find(valid);
        if isempty(iv), st.window = [nan nan];
        else, st.window = [cfg.Vgrid(iv(1)) cfg.Vgrid(iv(end))]; end
        R = [R st]; %#ok<AGROW>
        fprintf('%-5s  s_l/s_g=%.2f  window = [%.2f, %.2f] V   (Ns=%d)\n', ...
            st.gate, st.localScale, st.window(1), st.window(2), cfg.NsWindow);
    end
end
end


%% =======================================================================
%  ONE SAMPLE: all 2^N patterns at (V, T)
%  why: 0 ok | 1 output missed logic-0 band | 2 operand left disturb band
%       3 hold pattern lost logic-1 output | 4 switch timeout (no crossing
%       within the 10 ns budget)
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
    s = runGateMM(N, P, sw, num, V, pats(ip,:), num.budget, num.budget, crit);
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
function P = devParams(p, PNAME, sg, sl, zg, zl, N)
% zl : (N+1) x nPar
P = p;
for j = 1:numel(PNAME)
    f = PNAME{j};
    P.(f) = p.(f) * (1 + sg(j)*zg(j)) * (1 + sl(j)*zl(:,j)).';
end
if size(zl,1) ~= N+1, error('zl size'); end
end

function [ZG, ZL] = drawZ(Ns, nDev, nPar, tr)
ZG = truncN([Ns nPar], tr);
ZL = truncN([Ns nDev nPar], tr);
end

function z = truncN(sz, tr)
z = randn(sz);
bad = abs(z) > tr;
while any(bad(:))
    z(bad) = randn(nnz(bad), 1);
    bad = abs(z) > tr;
end
end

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

function s = mechName(w)
M = {'output missed logic-0 band','operand left disturb band', ...
     'hold pattern lost logic-1 output','switch timeout'};
if w >= 1 && w <= 4, s = M{w}; else, s = ''; end
end

function u = cpUpper(k, n, a)
% one-sided Clopper-Pearson upper bound at confidence 1-a
if k >= n, u = 1; return; end
u = betaincinv(1-a, k+1, n-k);
end

function q = prctileNR(x, pc)
x = sort(x(~isnan(x)));
if isempty(x), q = nan; return; end
q = x(max(1, ceil(pc/100*numel(x))));
end

function printFixed(st)
fprintf(['%-5s s_l/s_g=%.2f  fail %d/%d (Pu95=%.2e) [miss %d, disturb %d, ' ...
         'hold %d, timeout %d]\n'], st.gate, st.localScale, st.nFail, st.Ns, ...
         st.pUpper, st.failByMech);
fprintf(['      t_req/T*: max %.4f  P99.9 %.4f | min ret. margin %.3f | ' ...
         'min hold margin %.3f | perm spread max %.2f %%\n'], st.tRatioMax, ...
         st.tRatioP999, st.mRetMin, st.mHoldMin, 100*st.permSpreadMax);
fprintf('      E_worst mean %.2f fJ  CV %.2f %%  P99.9 %.2f fJ  max %.2f fJ | Ipk %.3f mA\n', ...
    1e15*st.EwMean, st.EwCV, 1e15*st.EwP999, 1e15*st.EwMax, 1e3*st.IpkMax);
end
