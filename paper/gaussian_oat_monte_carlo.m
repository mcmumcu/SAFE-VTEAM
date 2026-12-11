%% ========================================================================
%  SAFE-VTEAM | PARAMETER-WISE TRUNCATED-GAUSSIAN COMPUTE-ENERGY ANALYSIS
%
%  Purpose
%  -------
%  For each VTEAM parameter separately
%
%      Ron -> Roff -> von -> voff -> kon -> koff -> alphaon -> alphaoff
%
%  draw samples from a Gaussian distribution truncated at +/-3 sigma,
%  while keeping the other seven parameters nominal.
%
%  The MAGIC compute voltage and pulse width are FIXED:
%
%      V* = 1.28 V
%      T* = 6.507088 ns
%
%  No voltage or pulse-width optimisation is performed inside Monte Carlo.
%
%  ENERGY DEFINITION
%  -----------------
%  Only COMPUTE-PHASE energy dissipated in the memristors is integrated:
%
%      Ecomp = integral_0^T [sum(Pinput_memristors) + Poutput_memristor] dt
%
%  Series switch resistance is included electrically in the current path,
%  but switch dissipation I^2*Rsw is deliberately NOT added to Ecomp.
%
%  STATISTICAL OUTPUTS
%  -------------------
%  For each parameter and each gate (NOT, NOR2, NOR3):
%    - parameter distribution (truncated Gaussian, +/-3 sigma)
%    - compute-energy PDF
%    - compute-energy CDF
%    - E_worst: mean, std, CV, P50, P90, P99, min, max
%    - E_mean : mean, std, CV, P50, P90, P99, min, max
%    - pattern-specific energy statistics for every input combination
%    - P_fail
%    - P(E > Ebudget | functional)
%    - P(E > Ebudget AND functional)
%    - P_bad = P(fail OR [functional AND E > Ebudget])
%    - P_good
%
%  IMPORTANT
%  ---------
%  The VTEAM PARAMETER is Gaussian. The resulting energy distribution is
%  NOT assumed Gaussian; it is obtained empirically from circuit simulation.
%
%  The SAME random parameter samples are reused for NOT/NOR2/NOR3 so that
%  comparisons between gates are not contaminated by different MC draws.
%
% ========================================================================

clc; clear; close all;

%% ------------------------------------------------------------------------
%  CONFIGURATION
% -------------------------------------------------------------------------

% ---- fixed MAGIC compute operating point ----
op.Vapp = 1.28;          % fixed compute voltage V* [V]
op.T    = 6.507088e-9;   % fixed compute pulse T* [s]

% Corner-derived compute-energy budget [J]: NOT / NOR2 / NOR3
% IMPORTANT: these budgets must use the SAME "full issued pulse" energy
% definition as this Monte Carlo analysis.
op.Ebudget = [482.7424, 480.2645, 477.8292] * 1e-15;

% ---- Monte Carlo settings ----
cfg.nSamples   = 10000;      % final Monte Carlo analysis
cfg.sigmaRule  = 3;          % +/- tolerance corresponds to +/-3 sigma
cfg.truncSigma = 3;          % REQUIRED here: truncate exactly at +/-3 sigma
cfg.seed       = 20260826;
cfg.makePlots  = true;
cfg.savePlots  = true;
cfg.saveTables = true;
cfg.outDir     = 'gaussian_compute_energy_results';

% Parallel option.
% If Parallel Computing Toolbox is unavailable, the code automatically
% falls back to a normal for-loop.
cfg.useParallel = true;

% Histogram resolution
cfg.paramBins  = 40;
cfg.energyBins = 50;

% Plot/readability controls
cfg.zeroSpreadRelTol = 1e-6;
cfg.energyMarginFrac = 0.08;
cfg.minRiskYMax      = 0.01;
tScript = tic;
% JOINT MONTE CARLO.
% The one-at-a-time study decomposes the response by parameter but cannot
% state the risk of a device in which all eight vary together. Row n of
% MC.theta is already a joint realization, since buildParameterSamples
% draws every parameter independently, so the joint study reads that
% matrix by rows where the OAT study reads it by columns: the same space,
% the same draws and the same acceptance criteria.
cfg.jointMC = true;      % run the joint study after the per-parameter one
cfg.nJoint  = 10000;     % samples; capped at cfg.nSamples inside mcJoint

if ~exist(cfg.outDir, 'dir')
    mkdir(cfg.outDir);
end

% ---- nominal VTEAM device ----
p.Ron      = 1e3;
p.Roff     = 300e3;
p.von      = 1.5;
p.voff     = -0.3;
p.alphaon  = 4;
p.alphaoff = 4;
p.kon      = -216.2;
p.koff     = 0.091;

p.won    = 0;
p.woff   = 3e-9;
p.deltav = 0.1;
p.pwin   = 10;

% ---- switch network ----
sw.Ron_on  = 2;     % ohm per conducting switch
sw.nSwitch = 2;     % number of series switches

% ---- numerical settings and logic criteria ----
num.dt_max      = 0.5e-12;
num.dt_min      = 1e-16;
num.slewFrac    = 0.01;
num.tauFrac     = 0.05;
num.bandFrac    = 1e-3;
num.holdFrac    = 1e-2;
num.vMargin     = 1e-3;

% false = disturb is judged from the actual resistance state, not merely
% from whether an instantaneous input voltage crosses a threshold.
num.voltageCrit = false;

% ---- parameter order and corner tolerance ----
% Column 1: struct field
% Column 2: display label
% Column 3: relative +/- corner extreme
PAR = { ...
    'Ron',      'R_{on}',         0.15
    'Roff',     'R_{off}',        0.30
    'von',      'v_{on}',         0.15
    'voff',     'v_{off}',        0.30
    'kon',      'k_{on}',         0.15
    'koff',     'k_{off}',        0.30
    'alphaon',  '\alpha_{on}',    0.15
    'alphaoff', '\alpha_{off}',   0.30 };

FANINS = [1 2 3];

%% ------------------------------------------------------------------------
%  PREPARE COMMON MONTE CARLO PARAMETER SAMPLES
% -------------------------------------------------------------------------

rng(cfg.seed, 'twister');

MC = buildParameterSamples(p, PAR, cfg);

printHeader(op, cfg, p, PAR, MC);

%% ------------------------------------------------------------------------
%  RUN NOT / NOR2 / NOR3
% -------------------------------------------------------------------------

R = cell(numel(FANINS), 1);

for i = 1:numel(FANINS)
    g = makeGate(FANINS(i));

    fprintf('\n============================================================\n');
    fprintf('Running %s\n', g.name);
    fprintf('============================================================\n');

    R{i} = mcEnergy(g, p, sw, num, op, op.Ebudget(i), PAR, MC, cfg);

    printGate(R{i}, PAR);
end

%% ------------------------------------------------------------------------
%  JOINT MONTE CARLO AT THE FIXED OPERATING POINT
% -------------------------------------------------------------------------

if cfg.jointMC

    fprintf('\n');
    fprintf('================================================================\n');
    fprintf(' JOINT MONTE CARLO -- ALL EIGHT PARAMETERS VARIED TOGETHER\n');
    fprintf('================================================================\n');
    fprintf(' samples            : %d\n', min(cfg.nJoint, cfg.nSamples));
    fprintf(' operating point    : %.4f V / %.6f ns\n', op.Vapp, op.T*1e9);
    fprintf(' parameter space    : identical to the corner box, truncated\n');
    fprintf('                      at +/-%d sigma\n', cfg.truncSigma);
    fprintf('\n');

    tJoint = tic;
    RJ = cell(numel(FANINS), 1);

    for i = 1:numel(FANINS)
        g = makeGate(FANINS(i));
        fprintf('  %-5s ... ', g.name);
        RJ{i} = mcJoint(g, p, sw, num, op, op.Ebudget(i), PAR, MC, cfg);
        fprintf('done (%d functional failures)\n', RJ{i}.nFail);
    end

    fprintf('\n wall-clock         : %.1f s\n', toc(tJoint));

    printJoint(RJ, R, PAR);

    if cfg.saveTables
        if ~exist(cfg.outDir,'dir'), mkdir(cfg.outDir); end
        gateNames = strings(numel(RJ),1);
        for i = 1:numel(RJ)
            gateNames(i) = string(RJ{i}.g.name);
        end
        TJ = table( ...
            gateNames, ...
            cellfun(@(x) x.nFail,          RJ), ...
            cellfun(@(x) x.stat.mean*1e15, RJ), ...
            cellfun(@(x) x.stat.std*1e15,  RJ), ...
            cellfun(@(x) x.p99*1e15,       RJ), ...
            cellfun(@(x) x.p999*1e15,      RJ), ...
            cellfun(@(x) x.Ebudget*1e15,   RJ), ...
            cellfun(@(x) x.Ebudget/x.p999, RJ), ...
            'VariableNames', {'Gate','Failures','Mean_fJ','Std_fJ', ...
                              'P99_fJ','P999_fJ','CornerBound_fJ', ...
                              'BoundOverP999'});
        writetable(TJ, fullfile(cfg.outDir,'joint_monte_carlo.csv'));
        fprintf(' table written      : %s\n', ...
            fullfile(cfg.outDir,'joint_monte_carlo.csv'));
    end

end

%% ------------------------------------------------------------------------
%  BUILD / DISPLAY / SAVE TABLES
% -------------------------------------------------------------------------

Tables        = cell(numel(R),1);
PatternTables = cell(numel(R),1);

for i = 1:numel(R)

    Tables{i} = makeProbabilityTable(R{i}, p, PAR, MC, cfg, op);
    PatternTables{i} = makePatternEnergyTable(R{i}, PAR);

    fprintf('\n\n============================================================\n');
    fprintf('%s - PARAMETER-WISE COMPUTE ENERGY SUMMARY\n', R{i}.g.name);
    fprintf('============================================================\n');
    disp(Tables{i});

    if cfg.saveTables
        csvName = fullfile(cfg.outDir, ...
            sprintf('%s_parameterwise_compute_energy.csv', R{i}.g.name));
        writetable(Tables{i}, csvName);

        csvPattern = fullfile(cfg.outDir, ...
            sprintf('%s_patternwise_compute_energy.csv', R{i}.g.name));
        writetable(PatternTables{i}, csvPattern);
    end
end

if cfg.saveTables
    xlsxName = fullfile(cfg.outDir, ...
        'VTEAM_Gaussian_Compute_Energy_Results.xlsx');

    for i = 1:numel(R)
        writetable(Tables{i}, xlsxName, 'Sheet', R{i}.g.name);

        patternSheet = sprintf('%s_Patterns', R{i}.g.name);
        writetable(PatternTables{i}, xlsxName, 'Sheet', patternSheet);
    end

    writeSigmaTable(p, PAR, MC, cfg, xlsxName);
end

%% ------------------------------------------------------------------------
%  SUMMARY
% -------------------------------------------------------------------------

printSummary(R, PAR);

%% ------------------------------------------------------------------------
%  PLOTS
% -------------------------------------------------------------------------

if cfg.makePlots
    plotParameterWiseResults(R, p, PAR, MC, cfg);
    plotSensitivityRanking(R, PAR, cfg);
    plotRiskSummary(R, PAR, cfg);
end

fprintf('\n============================================================\n');
fprintf('Finished.\n');
fprintf('Results folder: %s\n', cfg.outDir);
nPat   = 0;
for i = 1:numel(FANINS), nPat = nPat + size(makeGate(FANINS(i)).pats,1); end
nSolve = size(PAR,1)*cfg.nSamples*nPat;
if cfg.jointMC, nSolve = nSolve + cfg.nJoint*nPat; end
fprintf('Gate solves: %d\n', nSolve);
fprintf('Wall-clock: %.1f s (%.2f min)\n', toc(tScript), toc(tScript)/60);
fprintf('============================================================\n');


%% ========================================================================
%  BUILD COMMON TRUNCATED-GAUSSIAN PARAMETER SAMPLES
% ========================================================================

function MC = buildParameterSamples(p, PAR, cfg)

N  = cfg.nSamples;
nP = size(PAR,1);

MC.theta = zeros(N, nP);
MC.mu    = zeros(1, nP);
MC.sigma = zeros(1, nP);
MC.low   = zeros(1, nP);
MC.high  = zeros(1, nP);

for j = 1:nP
    field = PAR{j,1};

    mu = p.(field);
    sg = abs(mu) * PAR{j,3} / cfg.sigmaRule;

    MC.mu(j)    = mu;
    MC.sigma(j) = sg;
    MC.low(j)   = mu - cfg.truncSigma*sg;
    MC.high(j)  = mu + cfg.truncSigma*sg;

    for n = 1:N
        MC.theta(n,j) = drawTruncated(mu, sg, cfg.truncSigma);
    end
end
end


%% ========================================================================
%  MONTE CARLO FOR ONE GATE
% ========================================================================

function out = mcEnergy(g, p, sw, num, op, Ebudget, PAR, MC, cfg)

nP   = size(PAR,1);
nPat = size(g.pats,1);
N    = cfg.nSamples;

out.g       = g;
out.Ebudget = Ebudget;

out.Epat   = nan(N, nP, nPat);   % compute energy for each input pattern
out.Eworst = nan(N, nP);         % max energy over patterns
out.Emean  = nan(N, nP);         % uniform-pattern mean energy
out.fail   = false(N, nP);

% Use parallel execution only if requested and available.
usePar = canUseParallel(cfg.useParallel);

for j = 1:nP

    field = PAR{j,1};
    fprintf('  %-9s ... ', field);

    thetaJ = MC.theta(:,j);

    EpatJ   = nan(N, nPat);
    EworstJ = nan(N, 1);
    EmeanJ  = nan(N, 1);
    failJ   = false(N, 1);

    if usePar
        parfor n = 1:N
            q = p;
            q.(field) = thetaJ(n);
            q = repair(q, p);

            [ep, ok] = energyOfSample(g, q, sw, num, op);

            if ok
                EpatJ(n,:) = ep(:).';
                EworstJ(n) = max(ep);
                EmeanJ(n)  = mean(ep);
            else
                failJ(n) = true;
            end
        end
    else
        for n = 1:N
            q = p;
            q.(field) = thetaJ(n);
            q = repair(q, p);

            [ep, ok] = energyOfSample(g, q, sw, num, op);

            if ok
                EpatJ(n,:) = ep(:).';
                EworstJ(n) = max(ep);
                EmeanJ(n)  = mean(ep);
            else
                failJ(n) = true;
            end
        end
    end

    out.Epat(:,j,:) = reshape(EpatJ, [N 1 nPat]);
    out.Eworst(:,j) = EworstJ;
    out.Emean(:,j)  = EmeanJ;
    out.fail(:,j)   = failJ;

    out.stat(j) = energyStats(EworstJ, EmeanJ, failJ, Ebudget, N);

    fprintf('done\n');
end

% Mean compute energy by input pattern, averaged over all parameters'
% successful samples. This is supplementary information only.
out.patMean = squeeze(mean(out.Epat, [1 2], 'omitnan'));

end


%% ========================================================================
%  JOINT MONTE CARLO FOR ONE GATE
% ==================================================================

function out = mcJoint(g, p, sw, num, op, Ebudget, PAR, MC, cfg)
% All eight parameters varied simultaneously. Row n of MC.theta supplies
% the realization; the per-sample evaluator, the acceptance criteria and
% the energy convention are those of mcEnergy, so the joint and the
% one-at-a-time results are directly comparable.

N  = min(cfg.nJoint, size(MC.theta,1));
nP = size(PAR,1);

% Sliced out of the struct before the loop, so each iteration receives a
% numeric matrix and a cell of names rather than the whole MC object.
theta = MC.theta(1:N, :);
names = PAR(:,1);

Eworst = nan(N,1);
Emean  = nan(N,1);
fail   = false(N,1);

usePar = canUseParallel(cfg.useParallel);

if usePar

    parfor n = 1:N

        q = p;
        for j = 1:nP
            q.(names{j}) = theta(n,j);
        end
        q = repair(q, p);

        [ep, ok] = energyOfSample(g, q, sw, num, op);

        % Every sliced output is assigned on every path: parfor rejects a
        % variable that some iterations leave untouched.
        if ok
            Eworst(n) = max(ep);
            Emean(n)  = mean(ep);
            fail(n)   = false;
        else
            Eworst(n) = NaN;
            Emean(n)  = NaN;
            fail(n)   = true;
        end

    end

else

    for n = 1:N

        q = p;
        for j = 1:nP
            q.(names{j}) = theta(n,j);
        end
        q = repair(q, p);

        [ep, ok] = energyOfSample(g, q, sw, num, op);

        if ok
            Eworst(n) = max(ep);
            Emean(n)  = mean(ep);
            fail(n)   = false;
        else
            Eworst(n) = NaN;
            Emean(n)  = NaN;
            fail(n)   = true;
        end

    end

end

out.g       = g;
out.Ebudget = Ebudget;
out.N       = N;
out.nFail   = sum(fail);
out.fail    = fail;
out.Eworst  = Eworst;
out.Emean   = Emean;
out.stat    = energyStats(Eworst, Emean, fail, Ebudget, N);

e = Eworst(~fail & ~isnan(Eworst));
out.p99  = percentileNearestRank(e, 99);
out.p999 = percentileNearestRank(e, 99.9);
out.emax = max(e);

end


function printJoint(RJ, R, PAR)
% The comparison that matters is not the joint mean but the relation
% between the deterministic corner bound and the tail of the joint
% distribution it is meant to bound.

fprintf('\n per-gate joint statistics of the worst-pattern compute energy\n');
fprintf(' %-6s %8s %10s %9s %9s %10s %10s %12s\n', ...
    'gate','fails','mean fJ','std fJ','P99 fJ','P99.9 fJ', ...
    'bound fJ','bound/P99.9');

for i = 1:numel(RJ)
    r = RJ{i};
    fprintf(' %-6s %8d %10.2f %9.2f %9.2f %10.2f %10.2f %12.2f\n', ...
        r.g.name, r.nFail, r.stat.mean*1e15, r.stat.std*1e15, ...
        r.p99*1e15, r.p999*1e15, r.Ebudget*1e15, r.Ebudget/r.p999);
end

nTot = 0;  nBad = 0;
for i = 1:numel(RJ)
    nTot = nTot + RJ{i}.N;
    nBad = nBad + RJ{i}.nFail;
end

fprintf('\n');
if nBad == 0
    fprintf([' No functional failure in %d joint samples across the three\n' ...
             ' gates. Reported as P_fail < %.1e at 95%% confidence\n' ...
             ' (rule of three), not as zero.\n'], nTot, 3/nTot);
else
    fprintf(' %d of %d joint samples failed functionally (%.3g).\n', ...
        nBad, nTot, nBad/nTot);
end

% If the joint spread is close to the root-sum-square of the marginals the
% parameters act as independent contributions to the energy; well below it,
% the corner box describes a combination the distribution rarely produces.
fprintf('\n joint spread against the one-at-a-time marginals\n');
fprintf(' %-6s %12s %12s %10s\n','gate','joint CV %','RSS of CV %','ratio');

nP = size(PAR,1);
for i = 1:numel(RJ)
    cvJoint = 100*RJ{i}.stat.std / RJ{i}.stat.mean;
    cvMarg  = zeros(1,nP);
    for j = 1:nP
        s = R{i}.stat(j);
        cvMarg(j) = 100*s.std / s.mean;
    end
    cvRSS = sqrt(sum(cvMarg.^2));
    fprintf(' %-6s %12.2f %12.2f %10.2f\n', ...
        RJ{i}.g.name, cvJoint, cvRSS, cvJoint/cvRSS);
end

fprintf('\n');

end


%% ==================================================================
%  ENERGY STATISTICS
% ========================================================================

function s = energyStats(Eworst, Emean, failMask, Ebudget, Ntotal)

functionalWorstMask = ~failMask & ~isnan(Eworst);
functionalMeanMask  = ~failMask & ~isnan(Emean);

e = Eworst(functionalWorstMask);
m = Emean(functionalMeanMask);

nFail       = sum(failMask);
nFunctional = numel(e);

w = vectorStats(e);
a = vectorStats(m);

s.nTotal      = Ntotal;
s.nFunctional = nFunctional;
s.nFail       = nFail;

% E_worst statistics
s.mean = w.mean;
s.std  = w.std;
s.cv   = w.cv;
s.min  = w.min;
s.max  = w.max;
s.p50  = w.p50;
s.p90  = w.p90;
s.p99  = w.p99;

% E_mean statistics
s.meanOfMean = a.mean;
s.stdOfMean  = a.std;
s.cvOfMean   = a.cv;
s.minOfMean  = a.min;
s.maxOfMean  = a.max;
s.p50OfMean  = a.p50;
s.p90OfMean  = a.p90;
s.p99OfMean  = a.p99;

if isempty(e)

    s.nExceed       = 0;
    s.pFail         = nFail/Ntotal;
    s.pExceedCond   = nan;
    s.pExceedUncond = 0;
    s.pBad          = s.pFail;
    s.pGood         = 1-s.pBad;
    s.budgetUse     = nan;
    s.sigmaToBudget = nan;

else

    exceedMask = e > Ebudget;
    nExceed    = sum(exceedMask);

    s.nExceed = nExceed;
    s.pFail = nFail / Ntotal;
    s.pExceedCond = nExceed / nFunctional;
    s.pExceedUncond = nExceed / Ntotal;
    s.pBad = (nFail + nExceed) / Ntotal;
    s.pGood = 1 - s.pBad;

    s.budgetUse = s.mean / Ebudget;
    s.sigmaToBudget = ...
        (Ebudget - s.mean) / max(s.std, eps);
end

if nFail == 0
    s.zeroEventUpper95Fail = min(1, 3/Ntotal);
else
    s.zeroEventUpper95Fail = nan;
end

if s.nExceed == 0 && nFunctional > 0
    s.zeroEventUpper95ExceedCond = min(1, 3/nFunctional);
else
    s.zeroEventUpper95ExceedCond = nan;
end

if (nFail + s.nExceed) == 0
    s.zeroEventUpper95Bad = min(1, 3/Ntotal);
else
    s.zeroEventUpper95Bad = nan;
end

end


function s = vectorStats(x)

x = x(isfinite(x));

if isempty(x)
    s.mean = nan;
    s.std  = nan;
    s.cv   = nan;
    s.min  = nan;
    s.max  = nan;
    s.p50  = nan;
    s.p90  = nan;
    s.p99  = nan;
    s.n    = 0;
    return;
end

s.mean = mean(x);
s.std  = std(x);
s.cv   = s.std / max(abs(s.mean), eps);
s.min  = min(x);
s.max  = max(x);
s.p50  = percentileNearestRank(x, 50);
s.p90  = percentileNearestRank(x, 90);
s.p99  = percentileNearestRank(x, 99);
s.n    = numel(x);

end


%% ========================================================================
%  ONE SAMPLE: COMPUTE ENERGY OF EVERY INPUT PATTERN
% ========================================================================

function [ep, ok] = energyOfSample(g, q, sw, num, op)

crit = criteria(q, num);

% The complete issued compute pulse is integrated.
opt.stopAtCross = false;

% Functional failure is detected from actual state/resistance disturbance.
opt.abortOnDisturb = true;
opt.voltageCrit    = num.voltageCrit;

nPat = size(g.pats,1);

ep = zeros(nPat,1);
ok = true;

for ip = 1:nPat

    s = runGate( ...
        g.N, q, sw, num, ...
        op.Vapp, g.pats(ip,:), op.T, crit, opt);

    % Input-state failure
    if s.disturbed || ~s.inputsHeld
        ok = false;
        return;
    end

    % Logic-output correctness
    %
    % Output starts at Ron.
    % all-zero input -> output must remain logic 1 ~ Ron
    % any-one input  -> output must switch to logic 0 ~ Roff
    if any(g.pats(ip,:))
        if s.RoutEnd < crit.R0min - crit.resTol
            ok = false;
            return;
        end
    else
        if s.RoutMax > crit.R1max + crit.resTol
            ok = false;
            return;
        end
    end

    % Compute-phase MEMRISTOR energy only
    ep(ip) = s.Ecomp;
end
end


%% ========================================================================
%  TRUNCATED-GAUSSIAN SAMPLING
% ========================================================================

function v = drawTruncated(mu, sg, kTrunc)

if sg <= 0
    v = mu;
    return;
end

% Rejection sampling from N(mu,sg^2), restricted to +/-kTrunc sigma.
while true
    z = randn;
    if abs(z) <= kTrunc
        v = mu + sg*z;
        return;
    end
end
end


function q = repair(q, p)
% Numerical guard. Under the requested +/-3 sigma ranges these repairs
% should normally never be activated.

if q.Ron <= 0
    q.Ron = p.Ron*1e-2;
end

if q.Roff <= q.Ron*2
    q.Roff = q.Ron*2;
end

if q.von <= 0
    q.von = p.von*1e-2;
end

if q.voff >= 0
    q.voff = p.voff*1e-2;
end

if q.kon >= 0
    q.kon = p.kon*1e-2;
end

if q.koff <= 0
    q.koff = p.koff*1e-2;
end

if q.alphaon <= 0
    q.alphaon = 0.1;
end

if q.alphaoff <= 0
    q.alphaoff = 0.1;
end
end


%% ========================================================================
%  MAGIC / VTEAM SOLVER
% ========================================================================

function s = runGate(N, p, sw, num, Vapp, pattern, Tstop, crit, opt)

Ron   = p.Ron;
Rrng  = p.Roff - p.Ron;
won   = p.won;
wspan = p.woff - p.won;
von   = p.von;

x  = zeros(N,1);
r  = zeros(N,1);
dx = zeros(N,1);

% Inputs:
% logic 1 -> Ron -> x = won
% logic 0 -> Roff -> x = woff
for i = 1:N
    if pattern(i) == 1
        x(i) = p.won;
    else
        x(i) = p.woff;
    end
end

% MAGIC output preset = Ron
xo = p.won;

% Series switch resistance affects current but switch dissipation is not
% included in Ecomp.
Rsw = sw.nSwitch * sw.Ron_on;

R0min = crit.R0min;
vHi   = crit.vHi;

RonH  = crit.RonH  + crit.resTol;
RoffH = crit.RoffH - crit.resTol;

t        = 0;
Ecomp    = 0;
Ipk      = 0;
vinMax   = 0;
tcr      = nan;
held     = true;
disturbed = false;

RoutMax = Ron + Rrng*min(max((xo-won)/wspan,0),1);
Rprev   = RoutMax;

while t < Tstop

    % Parallel equivalent resistance of all input memristors
    ginv = 0;

    for i = 1:N
        r(i) = Ron + Rrng*min(max((x(i)-won)/wspan,0),1);
        ginv = ginv + 1/r(i);
    end

    rin = 1/ginv;
    ro  = Ron + Rrng*min(max((xo-won)/wspan,0),1);

    % Total branch current
    Itot = Vapp / (Rsw + rin + ro);

    % Voltage across the input parallel network and output memristor
    vin  = Itot * rin;
    vout = Itot * ro;

    if vin > vinMax
        vinMax = vin;
    end

    % Optional voltage-only disturb screening.
    % Disabled in the requested analysis; actual resistance preservation is
    % the governing criterion.
    if vin >= vHi && opt.voltageCrit
        disturbed = true;

        if opt.abortOnDisturb
            break;
        end
    end

    % Input-device state rates
    if vin > von
        for i = 1:N
            dx(i) = dxdt(vin, x(i), p);
        end

        slew = max(abs(dx(1:N)));
    else
        dx(1:N) = 0;
        slew = 0;
    end

    % Output sees opposite polarity
    do  = dxdt(-vout, xo, p);
    ado = abs(do);

    if ado > slew
        slew = ado;
    end

    % ---------------------------------------------------------------
    % COMPUTE-PHASE MEMRISTOR POWER ONLY
    % ---------------------------------------------------------------
    % Input memristors
    Pmem = 0;
    imax = abs(Itot);

    for i = 1:N
        ii = vin / r(i);
        Pmem = Pmem + abs(vin * ii);

        if abs(ii) > imax
            imax = abs(ii);
        end
    end

    % Output memristor
    Pmem = Pmem + abs(vout * Itot);

    % NOTE:
    % switch power Itot^2*Rsw is intentionally NOT added.
    % Therefore Ecomp below is memristor compute energy only.

    if imax > Ipk
        Ipk = imax;
    end

    % If there is no state motion, integrate constant instantaneous power
    % to the end of the issued compute pulse.
    if slew == 0
        Ecomp = Ecomp + Pmem*(Tstop - t);
        t = Tstop;
        break;
    end

    % Adaptive time step
    h = num.dt_max;

    hs = num.slewFrac*wspan/slew;
    if hs < h
        h = hs;
    end

    if ado > 0
        dist = abs(xo - p.woff);

        if dist > 0
            ht = num.tauFrac*dist/ado;

            if ht < h
                h = ht;
            end
        end
    end

    if h < num.dt_min
        h = num.dt_min;
    end

    if h > Tstop - t
        h = Tstop - t;
    end

    if h <= 0
        break;
    end

    % Compute energy integration
    Ecomp = Ecomp + Pmem*h;

    % State update: inputs
    for i = 1:N
        xi = x(i) + dx(i)*h;

        if xi < p.won
            xi = p.won;
        elseif xi > p.woff
            xi = p.woff;
        end

        x(i) = xi;
    end

    % State update: output
    xo = xo + do*h;

    if xo < p.won
        xo = p.won;
    elseif xo > p.woff
        xo = p.woff;
    end

    t = t + h;

    % Track output resistance and switching threshold crossing time
    ro2 = Ron + Rrng*min(max((xo-won)/wspan,0),1);

    if ro2 > RoutMax
        RoutMax = ro2;
    end

    if isnan(tcr) && Rprev < R0min && ro2 >= R0min
        tcr = (t-h) + h*(R0min - Rprev)/max(ro2 - Rprev, eps);

        if opt.stopAtCross
            break;
        end
    end

    Rprev = ro2;

    % Actual input-state preservation check
    if held && vin > von

        for i = 1:N

            ri = Ron + Rrng*min(max((x(i)-won)/wspan,0),1);

            if pattern(i) == 1
                % logic 1 input must remain in the Ron band
                if ri > RonH
                    held = false;
                    break;
                end
            else
                % logic 0 input must remain in the Roff band
                if ri < RoffH
                    held = false;
                    break;
                end
            end
        end

        if ~held && ~opt.voltageCrit
            disturbed = true;

            if opt.abortOnDisturb
                break;
            end
        end
    end
end

s.tCross     = tcr;
s.Ecomp      = Ecomp;
s.Ipeak      = Ipk;
s.vinMax     = vinMax;
s.RoutEnd    = Ron + Rrng*min(max((xo-won)/wspan,0),1);
s.RoutMax    = RoutMax;
s.inputsHeld = held;
s.disturbed  = disturbed;

end


%% ========================================================================
%  VTEAM STATE EQUATION
% ========================================================================

function dx = dxdt(Vm, x, p)

s = (x - p.won)/(p.woff - p.won);
s = min(max(s,0),1);

fON  = 1 - s^(2*p.pwin);
fOFF = 1 - (s-1)^(2*p.pwin);

if Vm > p.von

    dx = fOFF ...
        * smoothGT(Vm, p.von-p.deltav, p.von) ...
        * p.kon ...
        * ((Vm/p.von)-1)^p.alphaon;

elseif Vm < p.voff

    dx = fON ...
        * smoothLT(Vm, p.voff, p.voff+p.deltav) ...
        * p.koff ...
        * ((Vm/p.voff)-1)^p.alphaoff;

else
    dx = 0;
end
end


function y = smoothGT(v, vL, vH)

if v <= vL
    y = 0;
elseif v >= vH
    y = 1;
else
    y = smoothstep((v-vL)/(vH-vL));
end
end


function y = smoothLT(v, vL, vH)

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
y = z.^2 .* (3 - 2*z);
end


%% ========================================================================
%  LOGIC CRITERIA
% ========================================================================

function c = criteria(p, num)

rngR = p.Roff - p.Ron;

c.R0min = p.Roff - num.bandFrac*rngR;
c.R1max = p.Ron  + num.bandFrac*rngR;

c.RonH  = p.Ron  + num.holdFrac*rngR;
c.RoffH = p.Roff - num.holdFrac*rngR;

c.vHi = p.von  - abs(p.von)*num.vMargin;
c.vLo = p.voff + abs(p.voff)*num.vMargin;

c.resTol = max(1e-6, 1e-6*rngR);
end


%% ========================================================================
%  GATE DEFINITION
% ========================================================================

function g = makeGate(N)

g.N = N;

if N == 1
    g.name = 'NOT';
else
    g.name = sprintf('NOR%d', N);
end

g.pats = zeros(2^N, N);

for i = 0:(2^N-1)
    for k = 1:N
        g.pats(i+1,k) = bitget(i,k);
    end
end
end


%% ========================================================================
%  PERCENTILE
% ========================================================================

function v = percentileNearestRank(x, q)

x = sort(x(:));

if isempty(x)
    v = nan;
    return;
end

idx = ceil((q/100)*numel(x));
idx = max(1, min(numel(x), idx));

v = x(idx);
end


%% ========================================================================
%  PROBABILITY TABLE
% ========================================================================

function T = makeProbabilityTable(r, p, PAR, MC, cfg, op)

nP = size(PAR,1);

Parameter = strings(nP,1);
Nominal = zeros(nP,1);
Sigma = zeros(nP,1);
Sigma_pct = zeros(nP,1);
Lower_3sigma = zeros(nP,1);
Upper_3sigma = zeros(nP,1);

Budget_fJ = repmat(r.Ebudget*1e15, nP, 1);

Mean_Eworst_fJ = zeros(nP,1);
Std_Eworst_fJ  = zeros(nP,1);
CV_Eworst_pct  = zeros(nP,1);
P50_Eworst_fJ  = zeros(nP,1);
P90_Eworst_fJ  = zeros(nP,1);
P99_Eworst_fJ  = zeros(nP,1);
Min_Eworst_fJ  = zeros(nP,1);
Max_Eworst_fJ  = zeros(nP,1);

Mean_Emean_fJ = zeros(nP,1);
Std_Emean_fJ  = zeros(nP,1);
CV_Emean_pct  = zeros(nP,1);
P50_Emean_fJ  = zeros(nP,1);
P90_Emean_fJ  = zeros(nP,1);
P99_Emean_fJ  = zeros(nP,1);
Min_Emean_fJ  = zeros(nP,1);
Max_Emean_fJ  = zeros(nP,1);

P_fail = zeros(nP,1);
P_EgtBudget_givenFunctional = zeros(nP,1);
P_EgtBudget_andFunctional   = zeros(nP,1);
P_bad  = zeros(nP,1);
P_good = zeros(nP,1);

Upper95_ifZero_Pfail = nan(nP,1);
Upper95_ifZero_PExceedCond = nan(nP,1);
Upper95_ifZero_Pbad = nan(nP,1);

N_functional = zeros(nP,1);
N_fail       = zeros(nP,1);
N_exceed     = zeros(nP,1);

for j = 1:nP

    field = PAR{j,1};
    s = r.stat(j);

    Parameter(j) = string(field);
    Nominal(j) = p.(field);
    Sigma(j)   = MC.sigma(j);
    Sigma_pct(j) = 100*MC.sigma(j)/abs(MC.mu(j));
    Lower_3sigma(j) = MC.low(j);
    Upper_3sigma(j) = MC.high(j);

    Mean_Eworst_fJ(j) = s.mean*1e15;
    Std_Eworst_fJ(j)  = s.std*1e15;
    CV_Eworst_pct(j)  = 100*s.cv;
    P50_Eworst_fJ(j)  = s.p50*1e15;
    P90_Eworst_fJ(j)  = s.p90*1e15;
    P99_Eworst_fJ(j)  = s.p99*1e15;
    Min_Eworst_fJ(j)  = s.min*1e15;
    Max_Eworst_fJ(j)  = s.max*1e15;

    Mean_Emean_fJ(j) = s.meanOfMean*1e15;
    Std_Emean_fJ(j)  = s.stdOfMean*1e15;
    CV_Emean_pct(j)  = 100*s.cvOfMean;
    P50_Emean_fJ(j)  = s.p50OfMean*1e15;
    P90_Emean_fJ(j)  = s.p90OfMean*1e15;
    P99_Emean_fJ(j)  = s.p99OfMean*1e15;
    Min_Emean_fJ(j)  = s.minOfMean*1e15;
    Max_Emean_fJ(j)  = s.maxOfMean*1e15;

    P_fail(j) = s.pFail;
    P_EgtBudget_givenFunctional(j) = s.pExceedCond;
    P_EgtBudget_andFunctional(j)   = s.pExceedUncond;
    P_bad(j)  = s.pBad;
    P_good(j) = s.pGood;

    Upper95_ifZero_Pfail(j) = s.zeroEventUpper95Fail;
    Upper95_ifZero_PExceedCond(j) = s.zeroEventUpper95ExceedCond;
    Upper95_ifZero_Pbad(j) = s.zeroEventUpper95Bad;

    N_functional(j) = s.nFunctional;
    N_fail(j)       = s.nFail;
    N_exceed(j)     = s.nExceed;
end

T = table( ...
    Parameter, Nominal, Sigma, Sigma_pct, Lower_3sigma, Upper_3sigma, ...
    Budget_fJ, ...
    Mean_Eworst_fJ, Std_Eworst_fJ, CV_Eworst_pct, ...
    P50_Eworst_fJ, P90_Eworst_fJ, P99_Eworst_fJ, ...
    Min_Eworst_fJ, Max_Eworst_fJ, ...
    Mean_Emean_fJ, Std_Emean_fJ, CV_Emean_pct, ...
    P50_Emean_fJ, P90_Emean_fJ, P99_Emean_fJ, ...
    Min_Emean_fJ, Max_Emean_fJ, ...
    P_fail, P_EgtBudget_givenFunctional, P_EgtBudget_andFunctional, ...
    P_bad, P_good, ...
    Upper95_ifZero_Pfail, Upper95_ifZero_PExceedCond, ...
    Upper95_ifZero_Pbad, ...
    N_functional, N_fail, N_exceed);

T.Properties.Description = sprintf( ...
    ['%s, V=%.4f V, T=%.6f ns, N=%d, ' ...
     'memristor compute energy only; risk uses E_worst'], ...
    r.g.name, op.Vapp, op.T*1e9, cfg.nSamples);

end


function T = makePatternEnergyTable(r, PAR)

nP   = size(PAR,1);
nPat = size(r.g.pats,1);
nRows = nP*nPat;

Parameter = strings(nRows,1);
Pattern = strings(nRows,1);
PatternType = strings(nRows,1);
PatternIndex = zeros(nRows,1);
N_functionalSamples = zeros(nRows,1);

Mean_Epattern_fJ = nan(nRows,1);
Std_Epattern_fJ  = nan(nRows,1);
CV_Epattern_pct  = nan(nRows,1);
P50_Epattern_fJ  = nan(nRows,1);
P90_Epattern_fJ  = nan(nRows,1);
P99_Epattern_fJ  = nan(nRows,1);
Min_Epattern_fJ  = nan(nRows,1);
Max_Epattern_fJ  = nan(nRows,1);

row = 0;

for j = 1:nP

    for ip = 1:nPat

        row = row + 1;

        e = squeeze(r.Epat(:,j,ip));
        st = vectorStats(e);

        Parameter(row) = string(PAR{j,1});
        Pattern(row) = string(sprintf('%d', r.g.pats(ip,:)));
        PatternIndex(row) = ip-1;

        if any(r.g.pats(ip,:))
            PatternType(row) = "SWITCH";
        else
            PatternType(row) = "HOLD";
        end

        N_functionalSamples(row) = st.n;
        Mean_Epattern_fJ(row) = st.mean*1e15;
        Std_Epattern_fJ(row)  = st.std*1e15;
        CV_Epattern_pct(row)  = 100*st.cv;
        P50_Epattern_fJ(row)  = st.p50*1e15;
        P90_Epattern_fJ(row)  = st.p90*1e15;
        P99_Epattern_fJ(row)  = st.p99*1e15;
        Min_Epattern_fJ(row)  = st.min*1e15;
        Max_Epattern_fJ(row)  = st.max*1e15;
    end
end

T = table( ...
    Parameter, PatternIndex, Pattern, PatternType, N_functionalSamples, ...
    Mean_Epattern_fJ, Std_Epattern_fJ, CV_Epattern_pct, ...
    P50_Epattern_fJ, P90_Epattern_fJ, P99_Epattern_fJ, ...
    Min_Epattern_fJ, Max_Epattern_fJ);

T.Properties.Description = sprintf( ...
    '%s pattern-specific compute-energy statistics', r.g.name);

end


function writeSigmaTable(p, PAR, MC, cfg, xlsxName)

nP = size(PAR,1);

Parameter = strings(nP,1);
Nominal = zeros(nP,1);
CornerExtreme_pct = zeros(nP,1);
Sigma = zeros(nP,1);
Sigma_pct = zeros(nP,1);
LowerLimit = zeros(nP,1);
UpperLimit = zeros(nP,1);

for j = 1:nP
    field = PAR{j,1};

    Parameter(j) = string(field);
    Nominal(j) = p.(field);
    CornerExtreme_pct(j) = 100*PAR{j,3};

    Sigma(j) = MC.sigma(j);
    Sigma_pct(j) = 100*MC.sigma(j)/abs(MC.mu(j));

    LowerLimit(j) = MC.low(j);
    UpperLimit(j) = MC.high(j);
end

T = table( ...
    Parameter, Nominal, CornerExtreme_pct, Sigma, Sigma_pct, ...
    LowerLimit, UpperLimit);

T.SigmaRule = repmat(cfg.sigmaRule, nP, 1);
T.TruncationSigma = repmat(cfg.truncSigma, nP, 1);

writetable(T, xlsxName, 'Sheet', 'Parameter_Distributions');
end


%% ========================================================================
%  CONSOLE REPORTING
% ========================================================================

function printHeader(op, cfg, p, PAR, MC)

fprintf('\n================================================================\n');
fprintf('VTEAM PARAMETER-WISE TRUNCATED-GAUSSIAN COMPUTE ENERGY ANALYSIS\n');
fprintf('================================================================\n');

fprintf('Fixed compute voltage V*  = %.4f V\n', op.Vapp);
fprintf('Fixed compute pulse   T*  = %.6f ns\n', op.T*1e9);

fprintf('Compute-energy budgets    = %.4f / %.4f / %.4f fJ\n', ...
    op.Ebudget*1e15);

fprintf('Samples / parameter       = %d\n', cfg.nSamples);
fprintf('Corner interpretation     = +/- tolerance = +/- %g sigma\n', ...
    cfg.sigmaRule);
fprintf('Gaussian truncation       = +/- %g sigma\n', ...
    cfg.truncSigma);

fprintf('\n%-10s %13s %13s %10s %13s %13s\n', ...
    'parameter','nominal','sigma','sigma[%]','lower','upper');

for j = 1:size(PAR,1)

    field = PAR{j,1};

    fprintf('%-10s %13.6g %13.6g %10.3f %13.6g %13.6g\n', ...
        field, p.(field), MC.sigma(j), ...
        100*MC.sigma(j)/abs(MC.mu(j)), ...
        MC.low(j), MC.high(j));
end

fprintf('================================================================\n');
end


function printGate(r, PAR)

fprintf('\n--------------------------------------------------------------------------\n');
fprintf('%s | worst-pattern COMPUTE energy | budget = %.4f fJ\n', ...
    r.g.name, r.Ebudget*1e15);
fprintf('--------------------------------------------------------------------------\n');

fprintf('%-10s %9s %8s %7s %9s %9s %9s %9s %9s\n', ...
    'parameter', ...
    'mean[fJ]', ...
    'std[fJ]', ...
    'CV[%]', ...
    'p99[fJ]', ...
    'Pfail', ...
    'Pexc|fun', ...
    'Pbad', ...
    'Pgood');

for j = 1:size(PAR,1)

    s = r.stat(j);

    fprintf('%-10s %9.3f %8.3f %7.2f %9.3f %9.5f %9.5f %9.5f %9.5f\n', ...
        PAR{j,1}, ...
        s.mean*1e15, ...
        s.std*1e15, ...
        100*s.cv, ...
        s.p99*1e15, ...
        s.pFail, ...
        s.pExceedCond, ...
        s.pBad, ...
        s.pGood);
end

fprintf('\nPooled mean pattern energy across the eight one-at-a-time sweeps [fJ]:');
fprintf(' %.3f', r.patMean*1e15);

fprintf('\nPattern order: ');
for ip = 1:size(r.g.pats,1)
    fprintf('%s ', sprintf('%d', r.g.pats(ip,:)));
end
fprintf('\n');
end


function printSummary(R, PAR)

fprintf('\n\n################################################################\n');
fprintf('SUMMARY - PARAMETER EFFECT ON COMPUTE-ENERGY SPREAD AND RISK\n');
fprintf('################################################################\n');

fprintf('\nCoefficient of variation of functional Eworst [%%]\n');
fprintf('%-10s', 'parameter');

for i = 1:numel(R)
    fprintf(' %10s', R{i}.g.name);
end
fprintf('\n');

for j = 1:size(PAR,1)

    fprintf('%-10s', PAR{j,1});

    for i = 1:numel(R)
        fprintf(' %10.3f', 100*R{i}.stat(j).cv);
    end
    fprintf('\n');
end

fprintf('\nTotal bad-outcome probability Pbad\n');
fprintf('%-10s', 'parameter');

for i = 1:numel(R)
    fprintf(' %10s', R{i}.g.name);
end
fprintf('\n');

for j = 1:size(PAR,1)

    fprintf('%-10s', PAR{j,1});

    for i = 1:numel(R)
        fprintf(' %10.5f', R{i}.stat(j).pBad);
    end
    fprintf('\n');
end

fprintf('\nWorst parameter by Pbad for each gate:\n');

for i = 1:numel(R)

    vals = arrayfun(@(x) x.pBad, R{i}.stat);
    [mx, idx] = max(vals);

    fprintf('  %-5s : %-10s  Pbad = %.6f\n', ...
        R{i}.g.name, PAR{idx,1}, mx);
end

fprintf('################################################################\n');
end


%% ========================================================================
%  PARAMETER-WISE FIGURES
% ========================================================================

function plotParameterWiseResults(R, p, PAR, MC, cfg)

nP = size(PAR,1);
nG = numel(R);

for j = 1:nP

    field = PAR{j,1};

    fig = figure( ...
        'Name', sprintf('%s Gaussian + energy PDF CDF', field), ...
        'Position', [70 70 1450 850]);

    tl = tiledlayout(2,2, ...
        'TileSpacing','compact', ...
        'Padding','compact');

    % (a) parameter PDF
    nexttile;
    hold on; grid on; box on;

    xTheta = MC.theta(:,j);

    histogram(xTheta, cfg.paramBins, ...
        'Normalization','pdf', ...
        'FaceAlpha',0.35, ...
        'DisplayName','Monte Carlo');

    xg = linspace(MC.low(j), MC.high(j), 500);
    mu = MC.mu(j);
    sg = MC.sigma(j);
    k  = cfg.truncSigma;

    Z = erf(k/sqrt(2));
    fg = exp(-0.5*((xg-mu)/sg).^2) ./ ...
         (sg*sqrt(2*pi)*Z);

    plot(xg, fg, 'LineWidth',2, ...
        'DisplayName','Truncated Gaussian PDF');

    xline(mu, '--', 'LineWidth',1.5, ...
        'DisplayName','nominal');
    xline(MC.low(j), ':', 'LineWidth',1.2, ...
        'DisplayName','-3\sigma');
    xline(MC.high(j), ':', 'LineWidth',1.2, ...
        'DisplayName','+3\sigma');

    xlabel(parameterAxisLabel(field));
    ylabel('Probability density');
    title(sprintf('(a) %s parameter distribution', PAR{j,2}), ...
        'Interpreter','tex');
    legend('Location','best');

    % Data-driven energy display range
    allEnergy = [];

    for i = 1:nG
        e = R{i}.Eworst(:,j)*1e15;
        e = e(isfinite(e));
        allEnergy = [allEnergy; e(:)]; %#ok<AGROW>
    end

    if ~isempty(allEnergy)
        [xlo, xhi] = energyDisplayLimits( ...
            allEnergy, cfg.energyMarginFrac);
    else
        xlo = 0;
        xhi = 1;
    end

    % (b) E_worst PDF
    nexttile;
    hold on; grid on; box on;

    nSpread = 0;

    if isempty(allEnergy)

        text(0.5,0.5,'No functional samples', ...
            'Units','normalized', ...
            'HorizontalAlignment','center');

    else

        [edges, centers] = commonPdfEdges( ...
            allEnergy, cfg.energyBins);

        for i = 1:nG

            e = R{i}.Eworst(:,j)*1e15;
            e = e(isfinite(e));

            if isempty(e)
                continue;
            end

            if isZeroSpread(e, cfg.zeroSpreadRelTol)

                xline(mean(e), ...
                    'LineWidth',2.0, ...
                    'DisplayName', ...
                    sprintf('%s (no spread)', R{i}.g.name));

            else

                nSpread = nSpread + 1;

                counts = histcounts( ...
                    e, edges, ...
                    'Normalization','pdf');

                plot(centers, counts, ...
                    'LineWidth',1.8, ...
                    'DisplayName',R{i}.g.name);
            end
        end

        xlim([xlo xhi]);

        if nSpread == 0
            ylim([0 1]);
            text(0.5,0.88, ...
                'No observable energy spread for any gate', ...
                'Units','normalized', ...
                'HorizontalAlignment','center', ...
                'FontWeight','bold');
        end

        annotateEnergyBudgets(gca, R, xlo, xhi);
    end

    xlabel('Worst-pattern compute energy E_{worst} (fJ)');
    ylabel('Probability density');
    title('(b) Empirical compute-energy PDF');
    legend('Location','best');

    % (c) E_worst CDF
    nexttile;
    hold on; grid on; box on;

    for i = 1:nG

        e = R{i}.Eworst(:,j)*1e15;
        e = sort(e(isfinite(e)));

        if isempty(e)
            continue;
        end

        if isZeroSpread(e, cfg.zeroSpreadRelTol)

            m = mean(e);
            plot([m m], [0 1], ...
                'LineWidth',1.8, ...
                'DisplayName', ...
                sprintf('%s (no spread)',R{i}.g.name));

        else

            F = (1:numel(e))/numel(e);
            stairs(e, F, ...
                'LineWidth',1.8, ...
                'DisplayName',R{i}.g.name);
        end
    end

    xlim([xlo xhi]);
    ylim([0 1]);
    annotateEnergyBudgets(gca, R, xlo, xhi);

    xlabel('Worst-pattern compute energy E_{worst} (fJ)');
    ylabel('Cumulative probability');
    title('(c) Empirical compute-energy CDF');
    legend('Location','southeast');

    % (d) risk summary
    nexttile;
    hold on; grid on; box on;

    Risk = zeros(nG,3);

    for i = 1:nG
        s = R{i}.stat(j);
        Risk(i,1) = s.pFail;
        Risk(i,2) = s.pExceedUncond;
        Risk(i,3) = s.pBad;
    end

    RiskPlot = Risk;
    RiskPlot(~isfinite(RiskPlot)) = 0;

    bar(RiskPlot);

    set(gca, ...
        'XTick',1:nG, ...
        'XTickLabel', ...
        cellfun(@(x) x.g.name, R, 'UniformOutput',false));

    ylabel('Probability');
    title('(d) Failure / energy-budget risk');

    maxRisk = max(RiskPlot(:));

    if maxRisk <= 0

        yTop = max(cfg.minRiskYMax, 5/cfg.nSamples);
        ylim([0 yTop]);

        upper95 = min(1, 3/cfg.nSamples);

        text(0.5,0.55, ...
            sprintf(['No events observed (N = %d)\n' ...
                     'rule-of-three 95%% upper bound ~ %.4g'], ...
                     cfg.nSamples, upper95), ...
            'Units','normalized', ...
            'HorizontalAlignment','center', ...
            'FontWeight','bold');

    else

        yTop = min(1, max(cfg.minRiskYMax, 1.10*maxRisk));
        ylim([0 yTop]);
    end

    legend( ...
        {'P_{fail}', ...
         'P(functional \cap E>E_B)', ...
         'P_{bad}'}, ...
        'Location','best', ...
        'Interpreter','tex');

    title(tl, sprintf([ ...
        '%s: truncated-Gaussian VTEAM variation at fixed compute point ' ...
        'V^*=%.2f V, T^*=%.6f ns'], ...
        PAR{j,2}, 1.28, 6.507088), ...
        'Interpreter','tex');

    if cfg.savePlots
        pngName = fullfile(cfg.outDir, ...
            sprintf('%02d_%s_Gaussian_Energy_PDF_CDF.png', ...
            j, field));
        exportgraphics(fig, pngName, 'Resolution',300);
    end
end

end


%% ========================================================================
%  SENSITIVITY RANKING
% ========================================================================

function plotSensitivityRanking(R, PAR, cfg)

fig = figure( ...
    'Name','Compute-energy sensitivity ranking', ...
    'Position',[100 70 1100 760]);

nP = size(PAR,1);
Mworst = zeros(nP, numel(R));
Mmean  = zeros(nP, numel(R));

for i = 1:numel(R)
    for j = 1:nP
        Mworst(j,i) = 100*R{i}.stat(j).cv;
        Mmean(j,i)  = 100*R{i}.stat(j).cvOfMean;
    end
end

tl = tiledlayout(2,1, ...
    'TileSpacing','compact', ...
    'Padding','compact');

nexttile;
bar(Mworst); grid on; box on;
set(gca, ...
    'XTick',1:nP, ...
    'XTickLabel',PAR(:,1), ...
    'TickLabelInterpreter','none');
ylabel('CV of E_{worst} (%)', 'Interpreter','tex');
legend(cellfun(@(x) x.g.name, R, 'UniformOutput',false), ...
    'Location','best');
title('(a) Worst-pattern compute-energy spread');

nexttile;
bar(Mmean); grid on; box on;
set(gca, ...
    'XTick',1:nP, ...
    'XTickLabel',PAR(:,1), ...
    'TickLabelInterpreter','none');
ylabel('CV of E_{mean} (%)', 'Interpreter','tex');
legend(cellfun(@(x) x.g.name, R, 'UniformOutput',false), ...
    'Location','best');
title('(b) Uniform-input mean-operation energy spread');

title(tl, ...
    'VTEAM parameter contribution to compute-energy spread');

if cfg.savePlots
    exportgraphics(fig, ...
        fullfile(cfg.outDir, ...
        '09_Compute_Energy_Sensitivity_Ranking.png'), ...
        'Resolution',300);
end

end


%% ========================================================================
%  RISK SUMMARY
% ========================================================================

function plotRiskSummary(R, PAR, cfg)

nP = size(PAR,1);
nG = numel(R);

for metric = 1:3

    M = nan(nP,nG);

    for i = 1:nG
        for j = 1:nP

            switch metric
                case 1
                    M(j,i) = R{i}.stat(j).pFail;
                    metricName = 'P_{fail}';
                    fileStem   = 'Pfail';

                case 2
                    M(j,i) = R{i}.stat(j).pExceedCond;
                    metricName = 'P(E>E_B | functional)';
                    fileStem   = 'Conditional_Energy_Exceedance';

                case 3
                    M(j,i) = R{i}.stat(j).pBad;
                    metricName = 'P_{bad}';
                    fileStem   = 'Pbad';
            end
        end
    end

    fig = figure( ...
        'Name',fileStem, ...
        'Position',[120 120 1050 480]);

    Mplot = M;
    Mplot(~isfinite(Mplot)) = 0;

    bar(Mplot); grid on; box on;

    set(gca, ...
        'XTick',1:nP, ...
        'XTickLabel',PAR(:,1), ...
        'TickLabelInterpreter','none');

    ylabel(metricName, 'Interpreter','tex');

    legend( ...
        cellfun(@(x) x.g.name, R, 'UniformOutput',false), ...
        'Location','best');

    title(sprintf('%s by VTEAM parameter', metricName), ...
        'Interpreter','tex');

    maxVal = max(Mplot(:));

    if maxVal <= 0

        yTop = max(cfg.minRiskYMax, 5/cfg.nSamples);
        ylim([0 yTop]);

        upper95 = min(1, 3/cfg.nSamples);

        text(0.5,0.55, ...
            sprintf(['No events observed in plotted cases (N = %d)\n' ...
                     'rule-of-three 95%% upper bound ~ %.4g'], ...
                     cfg.nSamples, upper95), ...
            'Units','normalized', ...
            'HorizontalAlignment','center', ...
            'FontWeight','bold');

    else

        yTop = min(1, max(cfg.minRiskYMax, 1.10*maxVal));
        ylim([0 yTop]);
    end

    if cfg.savePlots
        exportgraphics(fig, ...
            fullfile(cfg.outDir, ...
            sprintf('10_%s.png', fileStem)), ...
            'Resolution',300);
    end
end

end


%% ========================================================================
%  PLOT HELPERS
% ========================================================================

function [edges, centers] = commonPdfEdges(x, nBins)

x = x(isfinite(x));

xmin = min(x);
xmax = max(x);

if xmin == xmax
    d = max(abs(xmin)*1e-3, 1e-6);
    xmin = xmin-d;
    xmax = xmax+d;
end

edges = linspace(xmin, xmax, nBins+1);
centers = 0.5*(edges(1:end-1) + edges(2:end));
end



function tf = isZeroSpread(e, relTol)

e = e(isfinite(e));

if numel(e) <= 1
    tf = true;
    return;
end

scale = max(abs(mean(e)), 1);
tf = (max(e)-min(e)) <= relTol*scale;

end


function [xlo, xhi] = energyDisplayLimits(e, marginFrac)

e = e(isfinite(e));

if isempty(e)
    xlo = 0;
    xhi = 1;
    return;
end

emin = min(e);
emax = max(e);

if emin == emax
    d = max(abs(emin)*0.05, 1);
else
    d = marginFrac*(emax-emin);
end

xlo = max(0, emin-d);
xhi = emax+d;

if xhi <= xlo
    xhi = xlo + 1;
end

end


function annotateEnergyBudgets(ax, R, xlo, xhi)

budgets = cellfun(@(x) x.Ebudget*1e15, R);
inside = budgets >= xlo & budgets <= xhi;

for i = 1:numel(R)
    if inside(i)
        xline(ax, budgets(i), '--', ...
            'LineWidth',1.0, ...
            'HandleVisibility','off');
    end
end

if any(~inside)

    pieces = cell(1,numel(R));

    for i = 1:numel(R)
        pieces{i} = sprintf('%s %.1f', ...
            R{i}.g.name, budgets(i));
    end

    note = sprintf( ...
        'E_B [fJ]: %s (outside displayed range)', ...
        strjoin(pieces,' / '));

    text(ax, 0.02,0.96, note, ...
        'Units','normalized', ...
        'HorizontalAlignment','left', ...
        'VerticalAlignment','top', ...
        'FontSize',8, ...
        'BackgroundColor','w', ...
        'Margin',3);
end

end


function txt = parameterAxisLabel(field)

switch field
    case 'Ron'
        txt = 'R_{on} (\Omega)';
    case 'Roff'
        txt = 'R_{off} (\Omega)';
    case 'von'
        txt = 'v_{on} (V)';
    case 'voff'
        txt = 'v_{off} (V)';
    case 'kon'
        txt = 'k_{on}';
    case 'koff'
        txt = 'k_{off}';
    case 'alphaon'
        txt = '\alpha_{on}';
    case 'alphaoff'
        txt = '\alpha_{off}';
    otherwise
        txt = field;
end
end


%% ========================================================================
%  PARALLEL-COMPUTING CHECK
% ========================================================================

function tf = canUseParallel(requested)

tf = false;

if ~requested
    return;
end

try
    tf = license('test','Distrib_Computing_Toolbox');

    if tf
        pool = gcp('nocreate');

        if isempty(pool)
            parpool;
        end
    end
catch
    tf = false;
end
end