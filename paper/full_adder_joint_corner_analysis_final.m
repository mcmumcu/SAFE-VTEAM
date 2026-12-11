%% ========================================================================
%  TOLERANCE-AWARE MAGIC 1-BIT FULL ADDER
%  Talati et al. latency-optimized conventional-memory schedule
%
%  Robust operating points used in this study
%  -------------------------------------------------------------
%  SET preset     : +3.0 V, 0.1148 ns  (exact initialization: every
%                   corner ends within 0.01 ohm of its own Ron)
%  RESET program  : -2.5 V, 0.7172 ns  (every corner within 0.01 ohm of
%                   its own Roff; used only if cfg.programInputs = true)
%  MAGIC compute  : +1.28 V, 6.5076 ns (gate-level T_op, converged, no derating)
%
%  Main verification
%  -------------------------------------------------------------
%  - Talati 13-cycle schedule: 1 initialization + 12 compute cycles
%  - NOT, NOR2 and NOR3 only
%  - 8 input vectors x 257 deterministic joint corners = 2056 FA runs
%  - Actual VTEAM states are propagated cycle-to-cycle; intermediate
%    memristors are NOT rounded back to ideal Ron/Roff after a gate.
%  - Every cycle checks all stored states against the corner-specific
%    resistance logic bands. Two bands are used, exactly as in the
%    primitive characterization: the tight write band for the device the
%    cycle has just programmed, and the looser retention band for every
%    device that is merely storing a value.
%
%  Logic convention
%  -------------------------------------------------------------
%  Logic 1 -> Ron
%  Logic 0 -> Roff
%
%  IMPORTANT
%  -------------------------------------------------------------
%  M4...M15 are preset to logic 1 using the selected robust SET pulse.
%  A, B and Cin are assumed to have been loaded before the FA schedule.
%  By default they start at ideal corner-specific Ron/Roff endpoints.
%  Set cfg.programInputs=true to additionally model input loading with the
%  selected SET/RESET pulses. Input-loading latency/energy are reported
%  separately and are NOT included in the 13-cycle FA latency.
%
% ========================================================================

clc; clear; close all;

%% --------------------------------------------------------------------- %%
% CONFIGURATION
%% --------------------------------------------------------------------- %%

cfg.useParallel     = true;
cfg.nWorkers        = [];       % [] = use MATLAB/profile default
cfg.programInputs   = false;    % optional end-to-end input programming
cfg.makePlots       = true;
cfg.captureTrace    = true;
cfg.saveResults     = true;
cfg.verboseFailures = true;

% RESOLUTION OF THIS RUN
%   'base' : step limits as reported in the paper (dt_max 0.5 ps,
%            dt_min 1e-16 s, slewFrac 0.01, tauFrac 0.05)
%   'fine' : all four limits halved -- the refinement check of Sec. 4.4
% Run the script twice, once with each setting. Every output file carries
% the tag, so the two runs never overwrite each other or the older
% full_adder_joint_corner_* files.
cfg.resolution = 'base';

%% --------------------------------------------------------------------- %%
% NOMINAL VTEAM PROFILE
%% --------------------------------------------------------------------- %%

p0.Ron = 1e3;
p0.Roff = 300e3;

p0.von  =  1.5;
p0.voff = -0.3;

p0.alphaon  = 4;
p0.alphaoff = 4;

p0.kon  = -216.2;
p0.koff = 0.091;

p0.won  = 0;
p0.woff = 3e-9;

p0.deltav = 0.1;
p0.pwin   = 10;

%% --------------------------------------------------------------------- %%
% SWITCH / NUMERICAL PARAMETERS
%% --------------------------------------------------------------------- %%

sw.Ron_on = 2;
sw.nSwitch = 2;
sw.Rseries = sw.Ron_on * sw.nSwitch;

num.dt_max   = 0.5e-12;
num.dt_min   = 1e-16;
num.slewFrac = 0.01;
num.tauFrac  = 0.05;
switch lower(cfg.resolution)
    case 'base'
    case 'fine'
        num.dt_max   = num.dt_max/2;
        num.dt_min   = num.dt_min/2;
        num.slewFrac = num.slewFrac/2;
        num.tauFrac  = num.tauFrac/2;
    otherwise
        error('cfg.resolution must be ''base'' or ''fine''.');
end
cfg.tag = [lower(cfg.resolution) '_relband'];
diary off
cfg.summaryFile = sprintf('full_adder_summary_%s.txt', cfg.tag);
if exist(cfg.summaryFile,'file'), delete(cfg.summaryFile); end
diary(cfg.summaryFile);      % console output is also written to this file
fprintf('Resolution: %s (dt_max %.3g ps, dt_min %.3g s, slewFrac %.4g, tauFrac %.4g)\n', ...
    cfg.tag, num.dt_max*1e12, num.dt_min, num.slewFrac, num.tauFrac);

% Logic-band definitions, kept identical to the primitive corner analysis.
%
% bandFrac applies to a memristor that has just been WRITTEN by the current
% cycle: the freshly computed gate output, and the presets of cycle 1.
%
% holdFrac applies to every memristor that is merely STORING a value while
% other devices are driven. The primitive characterization used the looser
% band for retention, and the operating point V = 1.28 V / T = 6.5076 ns
% was derived under that convention. Using the write band for retention as
% well would tighten the retention requirement tenfold and would make any
% failure impossible to attribute: physics, or a changed definition?
num.bandFrac = 1e-3;     % 0.1 % of the target endpoint -- freshly written device
num.holdFrac = 1e-2;     % 1.0 % of the stored endpoint -- stored operands

% THRESHOLD SEARCH FOR THE COMMON COMPUTE PULSE.
% Set cfg.Tsearch to a vector of candidate pulse widths to locate the
% smallest one for which every case passes. The search is run before the
% full sweep and, if it succeeds, comp.T is replaced by the value found.
% Leave empty to skip the search and use comp.T as configured.
%
% cfg.searchCorners restricts the search to a subset of joint corners.
% Only the corners that actually fail can determine the threshold, so
% seeding this with the failing indices from a previous run turns an hours
% long sweep into a few seconds. Leave empty to search over all corners.
cfg.Tsearch       = [];       % no search on this run
cfg.searchCorners = [];

% Optional compliance ceiling on the instantaneous device current. Inf
% disables the check. At +3.0 V a preset device draws at most 3.51 mA
% (Ron x0.85 corner), and the twelve parallel presets of cycle 1 draw
% roughly 42 mA from the source. The article assumes 3.6 mA per device.
num.Ilimit = inf;

%% --------------------------------------------------------------------- %%
% ROBUST OPERATING POINTS
%% --------------------------------------------------------------------- %%

prog.Vset   = +3.0;
prog.Vreset = -2.5;
comp.Vapp   = 1.28;

% EXACT INITIALIZATION.
% The pulse widths below are the times at which the slowest corner reaches
% its own endpoint within prog.residualTol (0.01 ohm): R <= Ron + 0.01 ohm
% for SET, R >= Roff - 0.01 ohm for RESET (worst over the 32 corners of the
% parameters that act on each branch). A residual of 0.01 ohm changes the
% subsequent compute time by about 0.015 ps, so every operation starts from
% the corner endpoint, as assumed by the gate-level analysis. No derating
% is applied: the criterion is already far inside the write band.
prog.residualTol = 0.01;        % ohm
prog.TsetRaw   = 0.1148e-9;
prog.TresetRaw = 0.7172e-9;

prog.TsetDerate   = 1.00;
prog.TresetDerate = 1.00;

prog.Tset   = prog.TsetRaw   * prog.TsetDerate;
prog.Treset = prog.TresetRaw * prog.TresetDerate;

% Common MAGIC compute pulse: the gate-level T_op, used unchanged.
% With exact initialization every logic-1 operand is a preset device at its
% corner Ron (MAGIC never writes logic 1 during compute), so the full adder
% should run at the same pulse as the isolated gates. This run verifies it.
% T_op from magic_logic_corner_analysis.m (endpoint-relative bands,
% band-edge operands): the CONVERGED crossing time of the limiting corner,
% 6.507575 ns (Richardson 2*T_fine - T_base), rounded up to 0.1 ps. The
% base-resolution value 6.507483 ns is short by ~0.09 ps and would fail a
% 'fine' verification. Replace with the T_op printed by the gate run.
comp.T      = 6.5076e-9;
comp.Tprim  = 6.5076e-9;     % primitive-level value, for the ratio

% Talati latency-optimized implementation:
% cycle 1 = preset; cycles 2...13 = 12 compute operations.
latency.preset = prog.Tset;
latency.compute = 12 * comp.T;
latency.fa = latency.preset + latency.compute;

fprintf('\n===============================================================\n');
fprintf(' TOLERANCE-AWARE MAGIC 1-BIT FULL ADDER\n');
fprintf('===============================================================\n');
fprintf(' SET preset       : %+7.3f V / %9.6f ns  (%.2fx of %9.6f ns)\n', ...
    prog.Vset,prog.Tset*1e9,prog.TsetDerate,prog.TsetRaw*1e9);
fprintf(' initialization target          : within %.3g ohm of the corner endpoint\n', ...
    prog.residualTol);
fprintf(' RESET programming: %+7.3f V / %9.6f ns  (%.2fx of %9.6f ns)\n', ...
    prog.Vreset,prog.Treset*1e9,prog.TresetDerate,prog.TresetRaw*1e9);
fprintf(' MAGIC compute    : %+7.3f V / %9.6f ns  (%.4fx of the %9.6f ns\n', ...
    comp.Vapp,comp.T*1e9,comp.T/comp.Tprim,comp.Tprim*1e9);
fprintf('                    primitive-level common pulse)\n');
fprintf(' 12-cycle compute latency       : %9.6f ns\n', ...
    latency.compute*1e9);
fprintf(' preset + compute FA latency    : %9.6f ns\n', ...
    latency.fa*1e9);
fprintf(' input programming included     : %s\n', ...
    onOff(cfg.programInputs));
fprintf(' write band / retention band    : %.2f %% / %.2f %% of the endpoint\n', ...
    100*num.bandFrac,100*num.holdFrac);
if isfinite(num.Ilimit)
    fprintf(' current compliance             : %.4g A\n',num.Ilimit);
else
    fprintf(' current compliance             : none\n');
end

% Each primary input is driven as an operand by four separate gates
% (A: cycles 2, 4, 6, 10; B: 2, 3, 7, 10; Cin: 3, 4, 8, 10), so a stored
% operand is exposed to disturb for 4*T_compute in total, whereas the
% primitive characterization only guaranteed survival of a single pulse.
% This accumulation is the reason the full schedule must be simulated with
% real state propagation rather than assembled from per-gate results.
fprintf(' operand disturb exposure       : 4 x %.6f ns = %.6f ns\n', ...
    comp.T*1e9,4*comp.T*1e9);

%% --------------------------------------------------------------------- %%
% BUILD 257 JOINT CORNERS
%% --------------------------------------------------------------------- %%

JOINT = { 'Ron',      0.85, 1.15
          'Roff',     0.70, 1.30
          'von',      0.85, 1.15
          'voff',     0.70, 1.30
          'kon',      0.85, 1.15
          'koff',     0.70, 1.30
          'alphaon',  0.85, 1.15
          'alphaoff', 0.70, 1.30 };

CJ = buildJointCorners(p0,JOINT);

nCorners = numel(CJ.q);
nVectors = 8;
nCases = nCorners*nVectors;

fprintf('\nJoint-corner set : 2^%d + nominal = %d corners\n', ...
    size(JOINT,1),nCorners);
fprintf('FA verification  : %d vectors x %d corners = %d complete runs\n', ...
    nVectors,nCorners,nCases);

%% --------------------------------------------------------------------- %%
% TALATI LATENCY-OPTIMIZED SCHEDULE
%% --------------------------------------------------------------------- %%

SCH = talatiSchedule();

fprintf('\nTalati latency-optimized compute schedule\n');
fprintf('---------------------------------------------------------------\n');
for q = 1:numel(SCH)
    fprintf('Cycle %2d : %-5s  inputs %-10s -> M%d\n', ...
        SCH(q).cycle,SCH(q).gate,indexString(SCH(q).inputs),SCH(q).out);
end

%% --------------------------------------------------------------------- %%
% PARALLEL POOL
%% --------------------------------------------------------------------- %%

cfg = startParallelPool(cfg);

%% --------------------------------------------------------------------- %%
% OPTIONAL: SMALLEST COMPUTE PULSE THAT PASSES
%% --------------------------------------------------------------------- %%
% A derating factor read off a round number only shows that the number is
% sufficient, not that it is necessary. This search locates the smallest
% candidate pulse for which every case in the search set passes, so that
% the factor can be quoted as a requirement.

if ~isempty(cfg.Tsearch)
    comp = searchComputePulse(CJ,p0,sw,num,prog,comp,SCH,cfg);
    latency.compute = 12 * comp.T;
    latency.fa      = latency.preset + latency.compute;
end

%% --------------------------------------------------------------------- %%
% EXHAUSTIVE 8 x 257 FULL-ADDER VERIFICATION
%% --------------------------------------------------------------------- %%

ok             = false(nCases,1);
sumDecoded     = -ones(nCases,1);
coutDecoded    = -ones(nCases,1);

EinitDev       = nan(nCases,1);
EinitSource    = nan(nCases,1);
EcomputeDev    = nan(nCases,1);
EcomputeSource = nan(nCases,1);
EloadDev       = zeros(nCases,1);
EloadSource    = zeros(nCases,1);
Tload          = zeros(nCases,1);

minMargin      = nan(nCases,1);
maxVin         = nan(nCases,1);
IpeakCase      = nan(nCases,1);
failCycle      = zeros(nCases,1);
failReason     = cell(nCases,1);
finalRsum      = nan(nCases,1);
finalRcout     = nan(nCases,1);
presetRes      = nan(nCases,1);

tAll = tic;

usePar = cfg.useParallel && hasPool();

if usePar

    parfor icase = 1:nCases

        [iv,ic] = caseIndices(icase,nVectors);

        A   = bitget(iv-1,3);
        B   = bitget(iv-1,2);
        Cin = bitget(iv-1,1);

        rr = runFullAdderCase( ...
            A,B,Cin,CJ.q{ic},sw,num,prog,comp,SCH,cfg,false);

        ok(icase)             = rr.ok;
        sumDecoded(icase)     = rr.sumDecoded;
        coutDecoded(icase)    = rr.coutDecoded;

        EinitDev(icase)       = rr.EinitDev;
        EinitSource(icase)    = rr.EinitSource;
        EcomputeDev(icase)    = rr.EcomputeDev;
        EcomputeSource(icase) = rr.EcomputeSource;
        EloadDev(icase)       = rr.EloadDev;
        EloadSource(icase)    = rr.EloadSource;
        Tload(icase)          = rr.Tload;

        minMargin(icase)      = rr.minMargin;
        maxVin(icase)         = rr.maxVin;
        IpeakCase(icase)      = rr.Ipeak;
        failCycle(icase)      = rr.failCycle;
        failReason{icase}     = rr.failReason;

        finalRsum(icase)      = rr.finalRsum;
        finalRcout(icase)     = rr.finalRcout;
        presetRes(icase)      = rr.presetResidual;

    end

else

    for icase = 1:nCases

        [iv,ic] = caseIndices(icase,nVectors);

        A   = bitget(iv-1,3);
        B   = bitget(iv-1,2);
        Cin = bitget(iv-1,1);

        rr = runFullAdderCase( ...
            A,B,Cin,CJ.q{ic},sw,num,prog,comp,SCH,cfg,false);

        ok(icase)             = rr.ok;
        sumDecoded(icase)     = rr.sumDecoded;
        coutDecoded(icase)    = rr.coutDecoded;

        EinitDev(icase)       = rr.EinitDev;
        EinitSource(icase)    = rr.EinitSource;
        EcomputeDev(icase)    = rr.EcomputeDev;
        EcomputeSource(icase) = rr.EcomputeSource;
        EloadDev(icase)       = rr.EloadDev;
        EloadSource(icase)    = rr.EloadSource;
        Tload(icase)          = rr.Tload;

        minMargin(icase)      = rr.minMargin;
        maxVin(icase)         = rr.maxVin;
        IpeakCase(icase)      = rr.Ipeak;
        failCycle(icase)      = rr.failCycle;
        failReason{icase}     = rr.failReason;

        finalRsum(icase)      = rr.finalRsum;
        finalRcout(icase)     = rr.finalRcout;
        presetRes(icase)      = rr.presetResidual;

    end

end

elapsed = toc(tAll);

%% --------------------------------------------------------------------- %%
% BUILD CASE TABLE
%% --------------------------------------------------------------------- %%

vectorIndex = zeros(nCases,1);
cornerIndex = zeros(nCases,1);
Avec = zeros(nCases,1);
Bvec = zeros(nCases,1);
Cvec = zeros(nCases,1);
Sexp = zeros(nCases,1);
Cexp = zeros(nCases,1);
cornerName = cell(nCases,1);

for icase = 1:nCases

    [iv,ic] = caseIndices(icase,nVectors);

    vectorIndex(icase) = iv;
    cornerIndex(icase) = ic;

    A = bitget(iv-1,3);
    B = bitget(iv-1,2);
    C = bitget(iv-1,1);

    Avec(icase) = A;
    Bvec(icase) = B;
    Cvec(icase) = C;

    Sexp(icase) = mod(A+B+C,2);
    Cexp(icase) = double((A+B+C) >= 2);

    cornerName{icase} = CJ.name{ic};

end

EtotalDev = EinitDev + EcomputeDev;
EtotalSource = EinitSource + EcomputeSource;

if cfg.programInputs
    EendToEndDev = EloadDev + EtotalDev;
    EendToEndSource = EloadSource + EtotalSource;
else
    EendToEndDev = EtotalDev;
    EendToEndSource = EtotalSource;
end

CaseTable = table( ...
    vectorIndex,cornerIndex,Avec,Bvec,Cvec,Sexp,Cexp, ...
    ok,sumDecoded,coutDecoded, ...
    EinitDev*1e15,EcomputeDev*1e15,EtotalDev*1e15, ...
    EinitSource*1e15,EcomputeSource*1e15,EtotalSource*1e15, ...
    EloadDev*1e15,Tload*1e9,EendToEndDev*1e15, ...
    minMargin,maxVin,IpeakCase*1e3,failCycle,failReason, ...
    finalRsum,finalRcout,presetRes,cornerName, ...
    'VariableNames',{ ...
    'VectorIndex','CornerIndex','A','B','Cin','S_expected','Cout_expected', ...
    'Valid','S_decoded','Cout_decoded', ...
    'EinitDev_fJ','EcomputeDev_fJ','EtotalDev_fJ', ...
    'EinitSource_fJ','EcomputeSource_fJ','EtotalSource_fJ', ...
    'EloadDev_fJ','Tload_ns','EendToEndDev_fJ', ...
    'MinLogicMargin_fracOfBand','MaxInputNodeVoltage_V','Ipeak_mA', ...
    'FailCycle','FailReason','Rsum_Ohm','Rcout_Ohm','PresetResidual_Ohm','Corner'});

%% --------------------------------------------------------------------- %%
% PER-VECTOR SUMMARY
%% --------------------------------------------------------------------- %%

inputLabel = strings(nVectors,1);
correctCorners = zeros(nVectors,1);
worstComputeEnergy_fJ = nan(nVectors,1);
worstTotalEnergy_fJ   = nan(nVectors,1);
avgComputeEnergy_fJ   = nan(nVectors,1);
avgTotalEnergy_fJ     = nan(nVectors,1);
minLogicMargin_pct    = nan(nVectors,1);
worstCornerEnergy     = strings(nVectors,1);
limitingCornerMargin  = strings(nVectors,1);

for iv = 1:nVectors

    idx = vectorIndex == iv;

    A = bitget(iv-1,3);
    B = bitget(iv-1,2);
    C = bitget(iv-1,1);

    inputLabel(iv) = sprintf('%d%d%d',A,B,C);
    correctCorners(iv) = sum(ok(idx));

    if any(idx)

        ecomp = EcomputeDev(idx);
        etot  = EtotalDev(idx);
        marg  = minMargin(idx);

        worstComputeEnergy_fJ(iv) = max(ecomp,[],'omitnan')*1e15;
        worstTotalEnergy_fJ(iv)   = max(etot,[],'omitnan')*1e15;
        avgComputeEnergy_fJ(iv)   = mean(ecomp,'omitnan')*1e15;
        avgTotalEnergy_fJ(iv)     = mean(etot,'omitnan')*1e15;
        minLogicMargin_pct(iv)    = min(marg,[],'omitnan')*100;   % % of band

        ids = find(idx);

        [~,kkE] = max(ecomp);
        worstCornerEnergy(iv) = string(cornerName{ids(kkE)});

        [~,kkM] = min(marg);
        limitingCornerMargin(iv) = string(cornerName{ids(kkM)});

    end

end

VectorSummary = table( ...
    inputLabel,correctCorners, ...
    repmat(nCorners,nVectors,1), ...
    avgComputeEnergy_fJ,worstComputeEnergy_fJ, ...
    avgTotalEnergy_fJ,worstTotalEnergy_fJ, ...
    minLogicMargin_pct,worstCornerEnergy,limitingCornerMargin, ...
    'VariableNames',{ ...
    'ABCin','CorrectCorners','TotalCorners', ...
    'AvgComputeEnergy_fJ','WorstComputeEnergy_fJ', ...
    'AvgTotalEnergy_fJ','WorstTotalEnergy_fJ', ...
    'MinLogicMargin_pctOfBand', ...
    'WorstEnergyCorner','MinimumMarginCorner'});

%% --------------------------------------------------------------------- %%
% GLOBAL LIMITING CASES
%% --------------------------------------------------------------------- %%

nOK = sum(ok);
nFail = nCases-nOK;

[worstComputeE,idxWorstCompute] = max(EcomputeDev);
[worstTotalE,idxWorstTotal] = max(EtotalDev);

validMargin = minMargin;
validMargin(~ok) = inf;
[minValidMargin,idxMinMargin] = min(validMargin);

if isinf(minValidMargin)
    idxMinMargin = 1;
end

if nFail > 0
    idxPrimary = find(~ok,1,'first');
else
    idxPrimary = idxMinMargin;
end

[ivPrimary,icPrimary] = caseIndices(idxPrimary,nVectors);

Apri = bitget(ivPrimary-1,3);
Bpri = bitget(ivPrimary-1,2);
Cpri = bitget(ivPrimary-1,1);

%% --------------------------------------------------------------------- %%
% PRINT RESULTS
%% --------------------------------------------------------------------- %%

fprintf('\n\n################################################################\n');
fprintf(' FULL-ADDER EXHAUSTIVE JOINT-CORNER RESULT\n');
fprintf('################################################################\n');

fprintf('Cases evaluated              : %d\n',nCases);
fprintf('Functionally/state valid     : %d / %d\n',nOK,nCases);
fprintf('Failed                       : %d\n',nFail);
fprintf('Wall-clock runtime           : %.2f s (%.2f min)\n', ...
    elapsed,elapsed/60);

fprintf('\nLatency definition\n');
fprintf('  Parallel preset            : %.6f ns\n',latency.preset*1e9);
fprintf('  12 compute cycles          : %.6f ns\n',latency.compute*1e9);
fprintf('  FA total (preset+compute)  : %.6f ns\n',latency.fa*1e9);

[maxRes,iRes] = max(presetRes);
[~,icRes] = caseIndices(iRes,nVectors);
fprintf('\nInitialization residual (preset R - corner Ron)\n');
fprintf('  maximum over all corners   : %.4g ohm  (target <= %.3g ohm)\n', ...
    maxRes,prog.residualTol);
fprintf('  at corner                  : %s\n',CJ.name{icRes});
if maxRes > prog.residualTol
    fprintf('  WARNING: initialization does not meet the target residual.\n');
end

fprintf('\nEnergy over all vector/corner cases\n');
fprintf('  Worst compute device energy: %.6f fJ\n',worstComputeE*1e15);
fprintf('  Worst total device energy  : %.6f fJ\n',worstTotalE*1e15);

fprintf('\nWorst-compute-energy case\n');
printCaseIdentity(idxWorstCompute,nVectors,CJ,EcomputeDev,minMargin,failCycle,failReason);

fprintf('\nWorst-total-energy case\n');
printCaseIdentity(idxWorstTotal,nVectors,CJ,EtotalDev,minMargin,failCycle,failReason);

if nFail == 0
    fprintf('\nMinimum valid logic-margin case\n');
    printCaseIdentity(idxMinMargin,nVectors,CJ,EtotalDev,minMargin,failCycle,failReason);
else
    fprintf('\nFirst failing case\n');
    printCaseIdentity(idxPrimary,nVectors,CJ,EtotalDev,minMargin,failCycle,failReason);
end

fprintf('\nPer-input summary\n');
disp(VectorSummary);

if nFail > 0

    bad = find(~ok);
    icB = zeros(numel(bad),1);
    ivB = zeros(numel(bad),1);
    for k = 1:numel(bad)
        [ivB(k),icB(k)] = caseIndices(bad(k),nVectors);
    end
    uc = unique(icB);

    fprintf('\nFAILURE SUMMARY\n');
    fprintf('---------------------------------------------------------------\n');
    fprintf(' failed complete executions : %d of %d\n',nFail,nCases);
    fprintf(' distinct corners involved  : %d of %d\n',numel(uc),numel(CJ.q));
    fprintf(' failing cycles observed    : %s\n', ...
        mat2str(unique(failCycle(bad)).'));
    fprintf('\n %8s %10s %28s\n','corner','vectors','failing cycles');
    for c = uc(:).'
        m = icB == c;
        fprintf(' %8d %7d/%-2d %28s\n', ...
            c,sum(m),nVectors,mat2str(unique(failCycle(bad(m))).'));
    end
    fprintf('---------------------------------------------------------------\n');

    if cfg.verboseFailures
        nshow = min(20,numel(bad));
        fprintf('\nFirst %d failures\n',nshow);
        for k = 1:nshow
            ii = bad(k);
            A = bitget(ivB(k)-1,3);
            B = bitget(ivB(k)-1,2);
            C = bitget(ivB(k)-1,1);
            fprintf('%2d) ABCin=%d%d%d, corner=%d, cycle=%d\n', ...
                k,A,B,C,icB(k),failCycle(ii));
            fprintf('    %s\n',CJ.name{icB(k)});
            fprintf('    %s\n',failReason{ii});
        end
    end

end


%% --------------------------------------------------------------------- %%
% RE-RUN THE PRIMARY LIMITING CASE WITH TRACE CAPTURE
%% --------------------------------------------------------------------- %%

Trace = [];

if cfg.captureTrace

    rrTrace = runFullAdderCase( ...
        Apri,Bpri,Cpri,CJ.q{icPrimary},sw,num,prog,comp,SCH,cfg,true);

    Trace = rrTrace.trace;

    fprintf('\nTrace case selected for plotting\n');
    fprintf('  ABCin  = %d%d%d\n',Apri,Bpri,Cpri);
    fprintf('  Corner = %s\n',CJ.name{icPrimary});

end

%% --------------------------------------------------------------------- %%
% SAVE RESULTS
%% --------------------------------------------------------------------- %%

if cfg.saveResults

    fCases = sprintf('full_adder_cases_%s.csv',   cfg.tag);
    fVec   = sprintf('full_adder_vectors_%s.csv', cfg.tag);
    fMat   = sprintf('full_adder_results_%s.mat', cfg.tag);
    writetable(CaseTable,fCases);
    writetable(VectorSummary,fVec);

    save(fMat, ...
        'CaseTable','VectorSummary','Trace', ...
        'CJ','SCH','cfg','p0','sw','num','prog','comp','latency');

    fprintf('\nSaved:\n  %s\n  %s\n  %s\n  %s\n', ...
        fCases, fVec, fMat, cfg.summaryFile);

end

%% --------------------------------------------------------------------- %%
% PLOTS
%% --------------------------------------------------------------------- %%

if cfg.makePlots

    figSummary = figure('Position',[80 80 1350 420]);
    tl = tiledlayout(1,3,'TileSpacing','compact','Padding','compact');

    nexttile;
    bar(categorical(inputLabel),worstComputeEnergy_fJ);
    grid on;
    xlabel('(A,B,C_{in})');
    ylabel('Worst compute energy (fJ)');
    title('257-corner worst compute energy');

    nexttile;
    bar(categorical(inputLabel),minLogicMargin_pct);
    grid on;
    xlabel('(A,B,C_{in})');
    ylabel('Minimum logic margin (% of R range)');
    title('Minimum retained logic margin');

    nexttile;
    bar(categorical(inputLabel),correctCorners);
    hold on;
    yline(nCorners,'--');
    grid on;
    ylim([0 nCorners*1.05]);
    xlabel('(A,B,C_{in})');
    ylabel('Valid corners');
    title('Full-adder corner coverage');

    title(tl,'Tolerance-aware MAGIC full adder');

    if ~isempty(Trace)

        figure('Position',[100 100 1250 650]);
        tl2 = tiledlayout(2,1,'TileSpacing','compact','Padding','compact');

        nexttile;
        hold on; grid on;

        % Show Talati intermediate/output memristors only.
        for m = 4:15
            semilogy(Trace.cycle,Trace.R(m,:),'LineWidth',1.1, ...
                'DisplayName',sprintf('M%d',m));
        end

        xlabel('Talati cycle');
        ylabel('Resistance (\Omega)');
        title(sprintf('State propagation, limiting case ABCin=%d%d%d', ...
            Apri,Bpri,Cpri));
        legend('Location','eastoutside');

        nexttile;
        yyaxis left;
        plot(Trace.computeCycle,Trace.gateOutputR,'o-','LineWidth',1.5);
        ylabel('Gate-output resistance (\Omega)');
        set(gca,'YScale','log');

        yyaxis right;
        plot(Trace.computeCycle,Trace.gateEnergyDev*1e15,'s-','LineWidth',1.5);
        ylabel('Gate device energy (fJ)');

        grid on;
        xlabel('Talati compute cycle');
        title('Cycle-resolved output state and energy');

        title(tl2,sprintf('Limiting joint corner: %s',CJ.name{icPrimary}), ...
            'Interpreter','none');

    end

end


%% ===================================================================== %%
% ONE COMPLETE TALATI FULL-ADDER RUN
%% ===================================================================== %%

if cfg.makePlots
    fPdf = sprintf('full_adder_summary_%s.pdf', cfg.tag);
    exportgraphics(figSummary, fPdf, 'ContentType','vector', ...
        'BackgroundColor','white');
    fprintf('  %s\n', fPdf);
end

diary off   % end of console log

function comp = searchComputePulse(CJ,p0,sw,num,prog,comp,SCH,cfg)
% Bisection-free scan over cfg.Tsearch, ascending. The first candidate for
% which every case passes is adopted.
%
% cfg.searchCorners restricts the corner set. Only corners that can fail
% determine the threshold, so seeding it with the failing indices of a
% previous full run reduces the search from hours to seconds. The value it
% returns is then confirmed by the full sweep that follows.

Tcand = sort(cfg.Tsearch(:)).';

if isempty(cfg.searchCorners)
    idx = 1:numel(CJ.q);
else
    idx = cfg.searchCorners(:).';
    idx = idx(idx >= 1 & idx <= numel(CJ.q));
end

fprintf('\n---------------------------------------------------------------\n');
fprintf(' COMPUTE-PULSE THRESHOLD SEARCH\n');
fprintf('---------------------------------------------------------------\n');
fprintf(' candidates : %d  (%.6f ... %.6f ns)\n', ...
    numel(Tcand),Tcand(1)*1e9,Tcand(end)*1e9);
fprintf(' corners    : %d of %d\n',numel(idx),numel(CJ.q));

if ~isempty(cfg.searchCorners)
    fprintf([' NOTE: the search set is a subset, so the result is a\n' ...
             '       candidate threshold. The full sweep below confirms it.\n']);
end

fprintf('\n %12s %10s %14s\n','T [ns]','passed','min margin');

Tfound = nan;

for it = 1:numel(Tcand)

    trial = comp;
    trial.T = Tcand(it);

    nPass = 0;
    nTot  = 0;
    mMin  = inf;

    for ic = idx
        for iv = 1:8

            A = bitget(iv-1,3);
            B = bitget(iv-1,2);
            C = bitget(iv-1,1);

            rr = runFullAdderCase( ...
                A,B,C,CJ.q{ic},sw,num,prog,trial,SCH,cfg,false);

            nTot = nTot + 1;

            if rr.ok
                nPass = nPass + 1;
            end

            if isfinite(rr.minMargin)
                mMin = min(mMin,rr.minMargin);
            end

        end
    end

    fprintf(' %12.6f %6d/%-4d %13.6f\n', ...
        Tcand(it)*1e9,nPass,nTot,mMin);

    if nPass == nTot && isnan(Tfound)
        Tfound = Tcand(it);
        break
    end

end

if isnan(Tfound)

    fprintf(['\n No candidate passed. Widen cfg.Tsearch upward before\n' ...
             ' reporting a derating factor.\n']);

else

    fprintf('\n smallest passing candidate : %.6f ns\n',Tfound*1e9);
    fprintf(' primitive-level pulse      : %.6f ns\n',comp.Tprim*1e9);
    fprintf(' arithmetic-level derating  : %.4f x (%+.2f %%)\n', ...
        Tfound/comp.Tprim,100*(Tfound/comp.Tprim-1));
    fprintf([' Resolution of this figure is the candidate spacing, so\n' ...
             ' quote it to no more precision than that spacing.\n']);

    comp.T = Tfound;

end

end


function rr = runFullAdderCase( ...
    A,B,Cin,p,sw,num,prog,comp,SCH,cfg,captureTrace)

% M1=A, M2=B, M3=Cin, M4...M15 are Talati temporary/output devices.
x = zeros(15,1);
logic = ones(15,1);

logic(1) = A;
logic(2) = B;
logic(3) = Cin;

% ---------------------------------------------------------------
% INPUT STATES
% ---------------------------------------------------------------

EloadDev = 0;
EloadSource = 0;
Tload = 0;

if cfg.programInputs

    bits = [A B Cin];

    % Same-polarity input writes are assumed parallel; positive SET and
    % negative RESET phases are counted separately.
    if any(bits == 1)
        Tload = Tload + prog.Tset;
    end
    if any(bits == 0)
        Tload = Tload + prog.Treset;
    end

    for m = 1:3

        if bits(m) == 1
            ss = runStandaloneProgramming( ...
                p,sw,num,prog.Vset,prog.Tset,p.woff);
        else
            ss = runStandaloneProgramming( ...
                p,sw,num,prog.Vreset,prog.Treset,p.won);
        end

        x(m) = ss.xEnd;
        EloadDev = EloadDev + ss.Edev;
        EloadSource = EloadSource + ss.Esource;

    end

else

    x(1) = logicToState(A,p);
    x(2) = logicToState(B,p);
    x(3) = logicToState(Cin,p);

end

% ---------------------------------------------------------------
% CYCLE 1: M4...M15 PRESET TO Ron USING ROBUST SET
% ---------------------------------------------------------------

preset = runStandaloneProgramming( ...
    p,sw,num,prog.Vset,prog.Tset,p.woff);

x(4:15) = preset.xEnd;
rr.presetResidual = preset.Rend - p.Ron;

% ASSUMPTION: the twelve presets are issued in one parallel cycle and each
% device is modelled independently through its own series resistance. A
% shared driver would see the twelve currents add and would drop more
% voltage across the common path, so this is the optimistic bound on the
% preset. Worst case is also assumed for the starting state: every device
% is taken to be at Roff before the preset.
EinitDev = 12*preset.Edev;
EinitSource = 12*preset.Esource;

IpeakAll = preset.Ipeak;

% M4...M15 were just written by the cycle-1 preset, so they are held to
% the write band; the three inputs are already stored operands.
[initOK,initMargin,badM] = checkAllStates(x,logic,p,num,4:15);

rr.ok = initOK;
rr.failCycle = 0;
rr.failReason = '';
rr.minMargin = initMargin;

if ~initOK
    rr.ok = false;
    rr.failCycle = 1;
    rr.failReason = sprintf( ...
        'preset/input state invalid at M%d after cycle 1',badM);
end

% ---------------------------------------------------------------
% TRACE STORAGE
% ---------------------------------------------------------------

if captureTrace

    trace.cycle = 1:13;
    trace.R = nan(15,13);
    trace.R(:,1) = statesToResistance(x,p);

    trace.computeCycle = (2:13).';
    trace.gateOutputR = nan(12,1);
    trace.gateEnergyDev = nan(12,1);
    trace.gateEnergySource = nan(12,1);
    trace.maxVin = nan(12,1);
    trace.gateName = strings(12,1);
    trace.outMem = zeros(12,1);

else
    trace = [];

end

% ---------------------------------------------------------------
% COMPUTE CYCLES 2...13
% ---------------------------------------------------------------

EcomputeDev = 0;
EcomputeSource = 0;
maxVinAll = 0;

if rr.ok

    for q = 1:numel(SCH)

        ins = SCH(q).inputs;
        out = SCH(q).out;

        expectedOut = double(~any(logic(ins)));

        gs = runMagicGateState( ...
            x,ins,out,p,sw,num,comp.Vapp,comp.T);

        x = gs.xEnd;

        EcomputeDev = EcomputeDev + gs.Edev;
        EcomputeSource = EcomputeSource + gs.Esource;
        maxVinAll = max(maxVinAll,gs.vinMax);
        IpeakAll = max(IpeakAll,gs.Ipeak);

        logic(out) = expectedOut;

        % Only the device written by this cycle is fresh.
        [stateOK,marg,badM] = checkAllStates(x,logic,p,num,out);
        rr.minMargin = min(rr.minMargin,marg);

        if captureTrace
            trace.R(:,q+1) = statesToResistance(x,p);
            trace.gateOutputR(q) = stateResistance(x(out),p);
            trace.gateEnergyDev(q) = gs.Edev;
            trace.gateEnergySource(q) = gs.Esource;
            trace.maxVin(q) = gs.vinMax;
            trace.gateName(q) = string(SCH(q).gate);
            trace.outMem(q) = out;
        end

        if ~stateOK

            rr.ok = false;
            rr.failCycle = SCH(q).cycle;

            badExpected = logic(badM);
            Rbad = stateResistance(x(badM),p);

            rr.failReason = sprintf( ...
                '%s cycle: M%d left logic-%d band (R=%.6g ohm)', ...
                SCH(q).gate,badM,badExpected,Rbad);

            break

        end

    end

end

% Fill the remaining trace columns after an early failure.
if captureTrace && ~rr.ok

    lastFilled = find(~all(isnan(trace.R),1),1,'last');

    if ~isempty(lastFilled) && lastFilled < size(trace.R,2)
        for k = lastFilled+1:size(trace.R,2)
            trace.R(:,k) = trace.R(:,lastFilled);
        end
    end

end

% ---------------------------------------------------------------
% FINAL OUTPUT DECODE
% ---------------------------------------------------------------

rr.sumDecoded  = decodeState(x(15),p,num);
rr.coutDecoded = decodeState(x(7),p,num);

rr.finalRsum  = stateResistance(x(15),p);
rr.finalRcout = stateResistance(x(7),p);

Sexpected = mod(A+B+Cin,2);
Cexpected = double((A+B+Cin) >= 2);

if rr.ok

    if rr.sumDecoded ~= Sexpected || rr.coutDecoded ~= Cexpected

        rr.ok = false;
        rr.failCycle = 13;
        rr.failReason = sprintf( ...
            'final arithmetic mismatch: expected S/C=%d/%d, decoded=%d/%d', ...
            Sexpected,Cexpected,rr.sumDecoded,rr.coutDecoded);

    end

end

rr.EinitDev = EinitDev;
rr.EinitSource = EinitSource;

rr.EcomputeDev = EcomputeDev;
rr.EcomputeSource = EcomputeSource;

rr.EloadDev = EloadDev;
rr.EloadSource = EloadSource;
rr.Tload = Tload;

rr.maxVin = maxVinAll;
rr.Ipeak  = IpeakAll;

% Compliance check, applied after the schedule so that a violation is
% reported as such rather than silently changing the trajectory.
if rr.ok && isfinite(num.Ilimit) && rr.Ipeak > num.Ilimit
    rr.ok = false;
    rr.failCycle = 0;
    rr.failReason = sprintf( ...
        'peak device current %.4g A exceeds the %.4g A compliance limit', ...
        rr.Ipeak,num.Ilimit);
end

if captureTrace
    rr.trace = trace;
else
    rr.trace = [];
end

end


%% ===================================================================== %%
% MAGIC GATE WITH ACTUAL STATE PROPAGATION
%% ===================================================================== %%
% Inputs are connected in parallel, in series with the output memristor.
% Input devices see +vin (SET direction).
% Output device sees -vout (RESET direction).
%
% Unlike the primitive characterization code, this function does NOT
% reinitialize the devices. It receives their actual state variables and
% returns the evolved states after the complete robust compute pulse.
%% ===================================================================== %%

function s = runMagicGateState(xAll,ins,out,p,sw,num,Vapp,Tstop)

N = numel(ins);

x = xAll(ins);
xo = xAll(out);

won = p.won;
woff = p.woff;
wspan = woff-won;

t = 0;
Edev = 0;
Esource = 0;
Ipeak = 0;
vinMax = 0;

while t < Tstop

    r = zeros(N,1);
    ginv = 0;

    for i = 1:N
        r(i) = stateResistance(x(i),p);
        ginv = ginv + 1/r(i);
    end

    rin = 1/ginv;
    ro = stateResistance(xo,p);

    Itot = Vapp/(sw.Rseries + rin + ro);

    vin = Itot*rin;
    vout = Itot*ro;

    vinMax = max(vinMax,vin);

    dx = zeros(N,1);
    slew = 0;

    for i = 1:N
        dx(i) = dxdt(vin,x(i),p);
        slew = max(slew,abs(dx(i)));
    end

    dxo = dxdt(-vout,xo,p);
    slew = max(slew,abs(dxo));

    Pdev = abs(vout*Itot);

    for i = 1:N
        ii = vin/r(i);
        Pdev = Pdev + abs(vin*ii);
        Ipeak = max(Ipeak,abs(ii));
    end

    Ipeak = max(Ipeak,abs(Itot));
    Psource = abs(Vapp*Itot);

    % All connected VTEAM states are fixed: integrate the remaining
    % constant power exactly and leave.
    if slew == 0

        Edev = Edev + Pdev*(Tstop-t);
        Esource = Esource + Psource*(Tstop-t);
        break

    end

    % Adaptive time step
    h = num.dt_max;

    hs = num.slewFrac*wspan/slew;
    if hs < h
        h = hs;
    end

    % Keep steps small near either state boundary.
    dist = min(abs(xo-won),abs(woff-xo));

    if abs(dxo) > 0 && dist > 0
        ht = num.tauFrac*dist/abs(dxo);
        if ht < h
            h = ht;
        end
    end

    if h < num.dt_min
        h = num.dt_min;
    end

    if h > Tstop-t
        h = Tstop-t;
    end

    if h <= 0
        break
    end

    Edev = Edev + Pdev*h;
    Esource = Esource + Psource*h;

    for i = 1:N

        xi = x(i) + dx(i)*h;

        if xi < won
            xi = won;
        elseif xi > woff
            xi = woff;
        end

        x(i) = xi;

    end

    xo = xo + dxo*h;

    if xo < won
        xo = won;
    elseif xo > woff
        xo = woff;
    end

    t = t+h;

end

xEnd = xAll;
xEnd(ins) = x;
xEnd(out) = xo;

s.xEnd = xEnd;
s.Edev = Edev;
s.Esource = Esource;
s.Ipeak = Ipeak;
s.vinMax = vinMax;

end


%% ===================================================================== %%
% STANDALONE SET / RESET PROGRAMMING OF ONE MEMRISTOR
%% ===================================================================== %%

function s = runStandaloneProgramming(p,sw,num,Vprog,Tstop,xStart)

won = p.won;
woff = p.woff;
wspan = woff-won;

x = xStart;

t = 0;
Edev = 0;
Esource = 0;
Ipeak = 0;

while t < Tstop

    R = stateResistance(x,p);

    I = Vprog/(sw.Rseries+R);
    Vm = I*R;

    dx = dxdt(Vm,x,p);
    slew = abs(dx);

    Pdev = abs(Vm*I);
    Psource = abs(Vprog*I);

    Ipeak = max(Ipeak,abs(I));

    if slew == 0

        Edev = Edev + Pdev*(Tstop-t);
        Esource = Esource + Psource*(Tstop-t);
        break

    end

    h = num.dt_max;

    hs = num.slewFrac*wspan/slew;
    if hs < h
        h = hs;
    end

    dist = min(abs(x-won),abs(woff-x));

    if dist > 0
        ht = num.tauFrac*dist/slew;
        if ht < h
            h = ht;
        end
    end

    if h < num.dt_min
        h = num.dt_min;
    end

    if h > Tstop-t
        h = Tstop-t;
    end

    if h <= 0
        break
    end

    Edev = Edev + Pdev*h;
    Esource = Esource + Psource*h;

    x = x + dx*h;

    if x < won
        x = won;
    elseif x > woff
        x = woff;
    end

    t = t+h;

end

s.xEnd = x;
s.Rend = stateResistance(x,p);
s.Edev = Edev;
s.Esource = Esource;
s.Ipeak = Ipeak;

end


%% ===================================================================== %%
% LOGIC VALIDITY / MARGIN
%% ===================================================================== %%

function [ok,minMargin,badM] = checkAllStates(x,logic,p,num,freshIdx)
% freshIdx lists the devices written by the cycle that has just finished.
% Those are held to the write band; everything else is held to the looser
% retention band, exactly as in the primitive characterization.
%
% The margin is normalised by the width of the band that applies, so it is
% 1 for a device sitting exactly on its ideal rail, 0 at the band edge and
% negative outside. Reporting it as a bare fraction of (Roff-Ron) would cap
% it at bandFrac and produce meaninglessly small numbers.

if nargin < 5
    freshIdx = [];
end

crit = logicCriteria(p,num);

isFresh = false(numel(x),1);
isFresh(freshIdx) = true;

ok = true;
minMargin = inf;
badM = 0;

for m = 1:numel(x)

    R = stateResistance(x(m),p);

    if isFresh(m)
        if logic(m) == 1, width = crit.bandFrac*p.Ron; else, width = crit.bandFrac*p.Roff; end
        hi1 = crit.R1max;
        lo0 = crit.R0min;
    else
        if logic(m) == 1, width = crit.holdFrac*p.Ron; else, width = crit.holdFrac*p.Roff; end
        hi1 = crit.R1maxHold;
        lo0 = crit.R0minHold;
    end

    if logic(m) == 1
        margin = (hi1-R)/width;      % logic 1 is valid for R <= hi1
    else
        margin = (R-lo0)/width;      % logic 0 is valid for R >= lo0
    end

    if margin < minMargin
        minMargin = margin;
    end

    if margin < -crit.marginTol

        ok = false;
        badM = m;
        return

    end

end

if isinf(minMargin)
    minMargin = nan;
end

end


function c = logicCriteria(p,num)

c.Rrng = p.Roff-p.Ron;

% Write band: applied to the device the current cycle has just programmed.
% Bands relative to the endpoint they refer to: a logic 1 at
% the corner Ron may exceed it by bandFrac*Ron (1.15 ohm at Ron = 1150 ohm),
% a logic 0 may fall below Roff by bandFrac*Roff.
c.R1max = p.Ron *(1 + num.bandFrac);
c.R0min = p.Roff*(1 - num.bandFrac);

% Retention band: applied to devices that are merely storing a value.
if isfield(num,'holdFrac')
    hf = num.holdFrac;
else
    hf = num.bandFrac;      % when no retention band is given
end

c.R1maxHold = p.Ron *(1 + hf);
c.R0minHold = p.Roff*(1 - hf);

c.bandFrac = num.bandFrac;
c.holdFrac = hf;

% Numerical margin tolerance, expressed as a fraction of R range.
c.marginTol = 1e-8;

end


function b = decodeState(x,p,num)
% Final read-out of a STORED result. The device was checked against the
% write band in the cycle that wrote it and against the retention band in
% every later cycle, so it is decoded with the retention band, consistent
% with those checks. Decoding with the write band would reject
% a stored result that the cycle checks accept -- e.g. Cout (M7), written
% in cycle 5 and used as an operand in cycle 11.

c = logicCriteria(p,num);
R = stateResistance(x,p);

if R <= c.R1maxHold
    b = 1;
elseif R >= c.R0minHold
    b = 0;
else
    b = -1;
end

end


%% ===================================================================== %%
% VTEAM MODEL
%% ===================================================================== %%

function dx = dxdt(Vm,x,p)

s = (x-p.won)/(p.woff-p.won);
s = min(max(s,0),1);

fON  = 1-s^(2*p.pwin);
fOFF = 1-(s-1)^(2*p.pwin);

if Vm > p.von

    dx = fOFF ...
        * smoothGT(Vm,p.von-p.deltav,p.von) ...
        * p.kon ...
        * ((Vm/p.von)-1)^p.alphaon;

elseif Vm < p.voff

    dx = fON ...
        * smoothLT(Vm,p.voff,p.voff+p.deltav) ...
        * p.koff ...
        * ((Vm/p.voff)-1)^p.alphaoff;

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
    y = 1-smoothstep((v-vL)/(vH-vL));
end

end


function y = smoothstep(z)

z = min(max(z,0),1);
y = z.^2.*(3-2*z);

end


function R = stateResistance(x,p)

s = (x-p.won)/(p.woff-p.won);
s = min(max(s,0),1);

R = p.Ron+(p.Roff-p.Ron)*s;

end


function R = statesToResistance(x,p)

R = zeros(size(x));

for k = 1:numel(x)
    R(k) = stateResistance(x(k),p);
end

end


function x = logicToState(bit,p)

if bit == 1
    x = p.won;
else
    x = p.woff;
end

end


%% ===================================================================== %%
% TALATI SCHEDULE
%% ===================================================================== %%

function S = talatiSchedule()

% Cycle 2: M4 = (A+B)'
S(1) = step(2,'NOR2',[1 2],4);

% Cycle 3: M5 = (B+C)'
S(2) = step(3,'NOR2',[2 3],5);

% Cycle 4: M6 = (C+A)'
S(3) = step(4,'NOR2',[3 1],6);

% Cycle 5: M7 = Cout = (M4+M5+M6)'
S(4) = step(5,'NOR3',[4 5 6],7);

% Cycle 6: M8 = A'
S(5) = step(6,'NOT',1,8);

% Cycle 7: M9 = B'
S(6) = step(7,'NOT',2,9);

% Cycle 8: M10 = C'
S(7) = step(8,'NOT',3,10);

% Cycle 9: M11 = (A'+B'+C')'
S(8) = step(9,'NOR3',[8 9 10],11);

% Cycle 10: M12 = (A+B+C)'
S(9) = step(10,'NOR3',[1 2 3],12);

% Cycle 11: M13 = (Cout + M12)'
S(10) = step(11,'NOR2',[7 12],13);

% Cycle 12: M14 = S' = (M11+M13)'
S(11) = step(12,'NOR2',[11 13],14);

% Cycle 13: M15 = S = NOT(M14)
S(12) = step(13,'NOT',14,15);

end


function s = step(cycle,gate,inputs,out)

s.cycle = cycle;
s.gate = gate;
s.inputs = inputs;
s.out = out;

end


%% ===================================================================== %%
% JOINT-CORNER BUILDER
%% ===================================================================== %%

function C = buildJointCorners(p,JOINT)

nP = size(JOINT,1);

C.q = {p};
C.name = {'nominal'};
C.nomIdx = 1;

for m = 0:(2^nP-1)

    q = p;
    lbl = '';

    for b = 1:nP

        f = JOINT{b,1};

        if bitget(m,b)
            mult = JOINT{b,3};
        else
            mult = JOINT{b,2};
        end

        q.(f) = p.(f)*mult;
        lbl = [lbl sprintf('%s x%.2f ',f,mult)]; %#ok<AGROW>

    end

    C.q{end+1} = q;
    C.name{end+1} = strtrim(lbl);

end

end


%% ===================================================================== %%
% PARALLEL SETUP
%% ===================================================================== %%

function cfg = startParallelPool(cfg)

if ~cfg.useParallel
    fprintf('\nParallel execution: OFF\n');
    return
end

if ~license('test','Distrib_Computing_Toolbox')

    warning('Parallel Computing Toolbox not detected; using serial mode.');
    cfg.useParallel = false;
    return

end

pool = gcp('nocreate');

if isempty(pool)

    try

        if isempty(cfg.nWorkers)
            pool = parpool('Processes');
        else
            pool = parpool('Processes',cfg.nWorkers);
        end

    catch

        try

            if isempty(cfg.nWorkers)
                pool = parpool('local');
            else
                pool = parpool('local',cfg.nWorkers);
            end

        catch ME

            warning('Parallel pool could not be started: %s',ME.message);
            cfg.useParallel = false;
            return

        end

    end

end

if ~isempty(pool)
    fprintf('\nParallel execution: ON (%d workers)\n',pool.NumWorkers);
end

end


function tf = hasPool()

tf = false;

try
    tf = ~isempty(gcp('nocreate'));
catch
    tf = false;
end

end


%% ===================================================================== %%
% REPORT / SMALL HELPERS
%% ===================================================================== %%

function [iv,ic] = caseIndices(icase,nVectors)

iv = mod(icase-1,nVectors)+1;
ic = floor((icase-1)/nVectors)+1;

end


function printCaseIdentity(idx,nVectors,CJ,E,minMargin,failCycle,failReason)

[iv,ic] = caseIndices(idx,nVectors);

A = bitget(iv-1,3);
B = bitget(iv-1,2);
C = bitget(iv-1,1);

fprintf('  ABCin            : %d%d%d\n',A,B,C);
fprintf('  corner index     : %d\n',ic);
fprintf('  corner           : %s\n',CJ.name{ic});
fprintf('  energy           : %.6f fJ\n',E(idx)*1e15);
fprintf('  minimum margin   : %.4f %% of the applicable band\n',minMargin(idx)*100);

if failCycle(idx) > 0
    fprintf('  fail cycle       : %d\n',failCycle(idx));
    fprintf('  reason           : %s\n',failReason{idx});
end

end


function s = indexString(v)

if numel(v) == 1
    s = sprintf('M%d',v);
else
    s = '[';
    for k = 1:numel(v)
        if k > 1
            s = [s ',']; %#ok<AGROW>
        end
        s = [s sprintf('M%d',v(k))]; %#ok<AGROW>
    end
    s = [s ']'];
end

end


function s = onOff(v)

if v
    s = 'ON';
else
    s = 'OFF';
end

end
