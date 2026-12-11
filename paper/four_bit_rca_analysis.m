%% ========================================================================
%  TOLERANCE-AWARE MAGIC FOUR-BIT RIPPLE-CARRY ADDER
%
%  Four one-bit stages, each executing the Talati thirteen-cycle schedule,
%  cascaded through the carry. The solver, the logic bands, the corner
%  builder and the schedule are the same code used for the one-bit study;
%  only the driver is new.
%
%  WHAT IS BEING TESTED
%  --------------------
%  Initialization is exact (+3.0 V / 0.1148 ns: every corner ends within
%  0.01 ohm of its own Ron), and the compute pulse is the gate-level T_op
%  = 6.5076 ns with no arithmetic derating. The one-bit adder passes all
%  2056 corner-vector executions at this point. A logic-0 carry is written
%  by a compute step and therefore sits inside its write band rather than
%  at Roff; the question is whether that residual compounds along the
%  carry chain. If it does not, the operating point transfers to wider
%  words without changing the pulse.
%
%  Waiting is not a source of extra stress. A device evolves only
%  while it is connected, so an operand that waits three stages does not
%  drift meanwhile; the disturb exposure of a primary input remains the
%  four gates of its own stage. The carry-path write error is the
%  four-bit effect.
%
%  DEVICE MAP (57 devices)
%     x(1:4)    A0..A3        x(5:8)  B0..B3        x(9) Cin
%     stage s   x(9+(s-1)*12 + (1:12))  holding that stage's M4..M15
%
%  COST
%  ----
%  A four-bit case is four times the work of a one-bit case. The complete
%  512 x 257 study is 131 584 executions and is not practical on a
%  workstation; the script therefore estimates the runtime from a timed
%  probe and refuses to start a run longer than cfg.maxHours unless it is
%  raised deliberately. Use the vector and corner subsets instead: the
%  scientific question above is answered by carry-propagating vectors at
%  the corners that were limiting in the one-bit study, not by brute force.
% ========================================================================

clc; clear; close all;

%% --------------------------------------------------------------------- %%
% CONFIGURATION
%% --------------------------------------------------------------------- %%

cfg.useParallel = true;
cfg.nWorkers    = [];
cfg.saveResults = true;
cfg.maxHours    = 6;          % refuse to start a longer run
% 'base' : step limits of the paper; 'fine' : all four limits halved.
cfg.resolution  = 'fine';
cfg.tag         = [cfg.resolution '_relband'];   % output-file tag

% Which of the 512 input vectors to run.
%   'all'    all 512
%   'stress' carry-propagating and boundary vectors, plus a spread (48)
cfg.vectorMode = 'stress';

% Which joint corners to run. Empty means all 257.
%   1          nominal
%   11 15 27 31 75 79 91 95
%              the eight corners that share the slowest OFF-side kinetics
%              and set T_op; they carry the minimum margin in the one-bit
%              run at this operating point
%   10 90      worst compute / worst total energy in that run
cfg.cornerSubset = [1 10 11 15 27 31 75 79 90 91 95];

%% --------------------------------------------------------------------- %%
% NOMINAL VTEAM PROFILE, SWITCH PATH, NUMERICS
%% --------------------------------------------------------------------- %%

p0.Ron = 1e3;     p0.Roff = 300e3;
p0.von = 1.5;     p0.voff = -0.3;
p0.alphaon = 4;   p0.alphaoff = 4;
p0.kon = -216.2;  p0.koff = 0.091;
p0.won = 0;       p0.woff = 3e-9;
p0.deltav = 0.1;  p0.pwin = 10;

sw.Ron_on = 2;  sw.nSwitch = 2;  sw.Rseries = sw.Ron_on*sw.nSwitch;

num.dt_max   = 0.5e-12;
num.dt_min   = 1e-16;
num.slewFrac = 0.01;
num.tauFrac  = 0.05;
switch lower(cfg.resolution)
    case 'base'
    case 'fine'
        num.dt_max   = num.dt_max/2;    num.dt_min  = num.dt_min/2;
        num.slewFrac = num.slewFrac/2;  num.tauFrac = num.tauFrac/2;
    otherwise
        error('cfg.resolution must be ''base'' or ''fine''.');
end
num.bandFrac = 1e-3;      % freshly written device, fraction of its endpoint
num.holdFrac = 1e-2;      % stored operands, fraction of their endpoint
num.Ilimit   = inf;

%% --------------------------------------------------------------------- %%
% OPERATING POINTS, IDENTICAL TO THE ONE-BIT STUDY
%% --------------------------------------------------------------------- %%
% Exact initialization: the slowest corner ends within prog.residualTol
% of its own endpoint.

prog.residualTol = 0.01;      % ohm
prog.Vset   = +3.0;
prog.Vreset = -2.5;

prog.TsetRaw   = 0.1148e-9;
prog.TresetRaw = 0.7172e-9;
prog.TsetDerate   = 1.00;
prog.TresetDerate = 1.00;
prog.Tset   = prog.TsetRaw*prog.TsetDerate;
prog.Treset = prog.TresetRaw*prog.TresetDerate;

comp.Vapp  = 1.28;
comp.T     = 6.5076e-9;       % gate-level T_op, converged (replace with the gate-run T_op)
comp.Tprim = 6.5076e-9;

% One-bit reference at this operating point (base resolution), used to
% check whether the carry chain erodes the margin.
ref1bit.minMarginPct = NaN;   % set to the one-bit minimum of the relband run

nStage  = 4;
nCycles = 12*nStage;

latency.preset  = prog.Tset;
latency.compute = nCycles*comp.T;
latency.fa      = latency.preset + latency.compute;

fprintf('\n===============================================================\n');
fprintf(' TOLERANCE-AWARE MAGIC FOUR-BIT RIPPLE-CARRY ADDER\n');
fprintf('===============================================================\n');
fprintf(' SET preset      : %+7.3f V / %9.6f ns  (target: within %.3g ohm of Ron)\n', ...
    prog.Vset,prog.Tset*1e9,prog.residualTol);
fprintf(' MAGIC compute   : %+7.3f V / %9.6f ns\n',comp.Vapp,comp.T*1e9);
fprintf(' stages          : %d, %d compute cycles in total\n',nStage,nCycles);
fprintf(' compute latency : %9.4f ns\n',latency.compute*1e9);
fprintf(' total latency   : %9.4f ns\n',latency.fa*1e9);
fprintf(' write / hold band: %.2f %% / %.2f %% of the endpoint\n', ...
    100*num.bandFrac,100*num.holdFrac);

%% --------------------------------------------------------------------- %%
% CORNERS, SCHEDULE, VECTORS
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
SCH = talatiSchedule();

if isempty(cfg.cornerSubset)
    cIdx = 1:numel(CJ.q);
else
    cIdx = cfg.cornerSubset(:).';
    cIdx = cIdx(cIdx >= 1 & cIdx <= numel(CJ.q));
end

VEC = buildVectorSet(cfg.vectorMode);

nV = size(VEC,1);
nC = numel(cIdx);
nCases = nV*nC;

fprintf('\n vectors : %d of 512 (%s)\n',nV,cfg.vectorMode);
fprintf(' corners : %d of %d\n',nC,numel(CJ.q));
fprintf(' cases   : %d\n',nCases);

%% --------------------------------------------------------------------- %%
% RUNTIME PROBE
%% --------------------------------------------------------------------- %%
% One case is timed before committing to the sweep, because the four-bit
% study is large enough that an unguarded run can take days.

cfg = startParallelPool(cfg);
nw = 1;
pl = gcp('nocreate');
if ~isempty(pl), nw = pl.NumWorkers; end

tp = tic;
probe = runFourBitCase(VEC(1,:),CJ.q{cIdx(1)},sw,num,prog,comp,SCH,nStage);
tcase = toc(tp);

estHours = nCases*tcase/nw/3600;

fprintf('\n one case takes %.2f s; estimated wall time %.2f h on %d workers\n', ...
    tcase,estHours,nw);

if estHours > cfg.maxHours
    error(['Estimated %.1f h exceeds cfg.maxHours = %.1f. Reduce ' ...
           'cfg.vectorMode or cfg.cornerSubset, or raise the limit ' ...
           'deliberately.'],estHours,cfg.maxHours);
end

%% --------------------------------------------------------------------- %%
% SWEEP
%% --------------------------------------------------------------------- %%

ok        = false(nCases,1);
Sdec      = -ones(nCases,1);
Cdec      = -ones(nCases,1);
Einit     = nan(nCases,1);
Ecomp     = nan(nCases,1);
minMarg   = nan(nCases,1);
Ipk       = nan(nCases,1);
presRes   = nan(nCases,1);
failCyc   = zeros(nCases,1);
failWhy   = cell(nCases,1);
failStage = zeros(nCases,1);

qs = CJ.q(cIdx);

tAll = tic;

parfor k = 1:nCases

    [iv,ic] = deal(mod(k-1,nV)+1, floor((k-1)/nV)+1);

    rr = runFourBitCase(VEC(iv,:),qs{ic},sw,num,prog,comp,SCH,nStage);

    ok(k)        = rr.ok;
    Sdec(k)      = rr.S;
    Cdec(k)      = rr.Cout;
    Einit(k)     = rr.Einit;
    Ecomp(k)     = rr.Ecomp;
    minMarg(k)   = rr.minMargin;
    Ipk(k)       = rr.Ipeak;
    presRes(k)   = rr.presetResidual;
    failCyc(k)   = rr.failCycle;
    failWhy{k}   = rr.failReason;
    failStage(k) = rr.failStage;

end

elapsed = toc(tAll);

%% --------------------------------------------------------------------- %%
% REPORT
%% --------------------------------------------------------------------- %%

Etot = Einit + Ecomp;

vecIdx = mod((1:nCases).'-1,nV)+1;
corIdx = cIdx(floor(((1:nCases).'-1)/nV)+1).';

Avec = VEC(vecIdx,1); Bvec = VEC(vecIdx,2); Cvec = VEC(vecIdx,3);
Sexp = mod(Avec+Bvec+Cvec,16);
Cexp = double(Avec+Bvec+Cvec >= 16);

fprintf('\n\n################################################################\n');
fprintf(' FOUR-BIT RIPPLE-CARRY RESULT\n');
fprintf('################################################################\n');
fprintf(' cases evaluated  : %d\n',nCases);
fprintf(' valid            : %d / %d\n',sum(ok),nCases);
fprintf(' failed           : %d\n',sum(~ok));
fprintf(' wall time        : %.1f s (%.2f h)\n',elapsed,elapsed/3600);

fprintf('\n compute energy   : mean %.1f fJ, worst %.1f fJ\n', ...
    mean(Ecomp,'omitnan')*1e15,max(Ecomp)*1e15);
fprintf(' initialization   : mean %.3f pJ, worst %.3f pJ\n', ...
    mean(Einit,'omitnan')*1e12,max(Einit)*1e12);
fprintf(' total energy     : mean %.3f pJ, worst %.3f pJ\n', ...
    mean(Etot,'omitnan')*1e12,max(Etot)*1e12);
fprintf(' peak current     : %.3f to %.3f mA\n',min(Ipk)*1e3,max(Ipk)*1e3);
fprintf(' preset residual  : max %.4g ohm (target <= %.3g ohm)\n', ...
    max(presRes),prog.residualTol);

vm = minMarg; vm(~ok) = inf;
[mm,km] = min(vm);
fprintf('\n minimum logic margin : %.4f %% of the applicable band\n',mm*100);
if isfinite(mm)
    fprintf('   vector A=%d B=%d Cin=%d, corner %d\n', ...
        Avec(km),Bvec(km),Cvec(km),corIdx(km));
    fprintf('   %s\n',CJ.name{corIdx(km)});
end

% Comparing with the one-bit minimum at the same operating point says
% whether the carry chain erodes the margin. Both minima are close to zero
% by construction (T_op is the crossing time of the slowest corner), so the
% difference is reported in ohm of the write band as well.
fprintf('\n one-bit minimum at the same point was %.5f %%\n',ref1bit.minMarginPct);
if isfinite(mm)
    fprintf(' four-bit minimum - one-bit minimum : %+.5f %% of the band\n', ...
        mm*100 - ref1bit.minMarginPct);
end

if any(~ok)
    bad = find(~ok);
    fprintf('\n first %d failures\n',min(10,numel(bad)));
    for i = 1:min(10,numel(bad))
        b = bad(i);
        fprintf('  A=%2d B=%2d Cin=%d corner %3d stage %d cycle %2d : %s\n', ...
            Avec(b),Bvec(b),Cvec(b),corIdx(b),failStage(b),failCyc(b),failWhy{b});
    end
end

% arithmetic cross-check on the valid cases
mism = ok & (Sdec ~= Sexp | Cdec ~= Cexp);
fprintf('\n arithmetic mismatches among valid cases : %d\n',sum(mism));

if cfg.saveResults

    T = table(vecIdx,corIdx,Avec,Bvec,Cvec,Sexp,Cexp,ok,Sdec,Cdec, ...
        Einit*1e15,Ecomp*1e15,Etot*1e15,minMarg,Ipk*1e3, ...
        failStage,failCyc,failWhy, ...
        'VariableNames',{'VectorIndex','CornerIndex','A','B','Cin', ...
        'S_expected','Cout_expected','Valid','S_decoded','Cout_decoded', ...
        'EinitDev_fJ','EcomputeDev_fJ','EtotalDev_fJ', ...
        'MinLogicMargin_fracOfBand','Ipeak_mA', ...
        'FailStage','FailCycle','FailReason'});

    T.PresetResidual_Ohm = presRes;
    fCsv = sprintf('four_bit_cases_%s.csv',cfg.tag);
    fMat = sprintf('four_bit_results_%s.mat',cfg.tag);
    writetable(T,fCsv);
    save(fMat,'T','CJ','VEC','cIdx','cfg', ...
        'p0','sw','num','prog','comp','latency');

    fprintf('\n saved %s and %s\n',fCsv,fMat);

end

fprintf('################################################################\n');


%% ===================================================================== %%
%  ONE COMPLETE FOUR-BIT ADDITION
%% ===================================================================== %%

function rr = runFourBitCase(vec,p,sw,num,prog,comp,SCH,nStage)

A = vec(1); B = vec(2); Cin = vec(3);

nDev = 9 + 12*nStage;

x     = zeros(nDev,1);
logic = ones(nDev,1);

for s = 1:nStage
    logic(s)   = bitget(A,s);
    logic(4+s) = bitget(B,s);
end
logic(9) = Cin;

for m = 1:9
    x(m) = logicToState(logic(m),p);
end

% ---- cycle 1: preset every intermediate ---------------------------
preset = runStandaloneProgramming(p,sw,num,prog.Vset,prog.Tset,p.woff);

x(10:end) = preset.xEnd;
rr.presetResidual = preset.Rend - p.Ron;

% Each of the 12*nStage intermediates is presumed to start at Roff and to
% be written by one parallel preset, as in the one-bit study.
rr.Einit  = 12*nStage*preset.Edev;
Ipeak     = preset.Ipeak;

[okInit,marg,badM] = checkAllStates(x,logic,p,num,10:nDev);

rr.ok         = okInit;
rr.minMargin  = marg;
rr.failCycle  = 0;
rr.failStage  = 0;
rr.failReason = '';

if ~okInit
    rr.failStage  = 0;
    rr.failReason = sprintf('preset/input state invalid at device %d',badM);
end

% ---- stages -------------------------------------------------------
Ecomp = 0;

if rr.ok

    for s = 1:nStage

        for q = 1:numel(SCH)

            ins = arrayfun(@(m) mapDevice(m,s,nStage), SCH(q).inputs);
            out = mapDevice(SCH(q).out,s,nStage);

            expected = double(~any(logic(ins)));

            gs = runMagicGateState(x,ins,out,p,sw,num,comp.Vapp,comp.T);

            x     = gs.xEnd;
            Ecomp = Ecomp + gs.Edev;
            Ipeak = max(Ipeak,gs.Ipeak);

            logic(out) = expected;

            [okc,marg,badM] = checkAllStates(x,logic,p,num,out);
            rr.minMargin = min(rr.minMargin,marg);

            if ~okc
                rr.ok         = false;
                rr.failStage  = s;
                rr.failCycle  = SCH(q).cycle;
                rr.failReason = sprintf( ...
                    '%s: device %d left logic-%d band (R = %.6g ohm)', ...
                    SCH(q).gate,badM,logic(badM), ...
                    stateResistance(x(badM),p));
                break
            end

        end

        if ~rr.ok, break; end

    end

end

% ---- decode -------------------------------------------------------
S = 0;
for s = 1:nStage
    b = decodeState(x(mapDevice(15,s,nStage)),p,num);
    if b < 0, S = -1; break; end
    S = S + b*2^(s-1);
end

rr.S     = S;
rr.Cout  = decodeState(x(mapDevice(7,nStage,nStage)),p,num);
rr.Ecomp = Ecomp;
rr.Ipeak = Ipeak;

Sexp = mod(A+B+Cin,16);
Cexp = double(A+B+Cin >= 16);

if rr.ok && (rr.S ~= Sexp || rr.Cout ~= Cexp)
    rr.ok         = false;
    rr.failStage  = nStage;
    rr.failCycle  = 13;
    rr.failReason = sprintf( ...
        'arithmetic mismatch: expected S/C = %d/%d, decoded %d/%d', ...
        Sexp,Cexp,rr.S,rr.Cout);
end

if rr.ok && isfinite(num.Ilimit) && rr.Ipeak > num.Ilimit
    rr.ok         = false;
    rr.failReason = sprintf('peak current %.4g A exceeds the limit', ...
        rr.Ipeak);
end

end


%% ===================================================================== %%
%  DEVICE MAP
%% ===================================================================== %%

function g = mapDevice(m,s,nStage) %#ok<INUSD>
% Local index m of stage s to a global device index.
%   m = 1,2,3 are that stage's A, B and carry-in operands
%   m = 4..15 are that stage's own intermediates

switch m
    case 1
        g = s;                       % A_s
    case 2
        g = 4 + s;                   % B_s
    case 3
        if s == 1
            g = 9;                   % the external carry-in
        else
            g = 9 + (s-2)*12 + 4;    % M7 of the previous stage
        end
    otherwise
        g = 9 + (s-1)*12 + (m-3);
end

end


%% ===================================================================== %%
%  INPUT VECTOR SETS
%% ===================================================================== %%

function V = buildVectorSet(mode)
% Rows are [A B Cin] with A and B in 0..15.

switch lower(mode)

    case 'all'
        V = zeros(512,3);
        r = 0;
        for a = 0:15
            for b = 0:15
                for c = 0:1
                    r = r+1;
                    V(r,:) = [a b c];
                end
            end
        end

    case 'stress'
        % Vectors chosen so that the carry actually ripples. The first
        % block propagates a carry through every stage, which is the
        % condition under which a compounding write error would show up;
        % the second block is a deterministic spread over the remaining
        % space so that the set is not purely adversarial.
        base = [15 1 0; 15 0 1; 14 1 1; 15 15 0; 15 15 1;
                 7 1 0;  7 9 0; 12 4 0;  8 8 0;  1 15 0;
                 0 0 0;  0 0 1; 10 5 0;  5 10 1;  9 7 0;  3 13 1];

        spread = zeros(32,3);
        r = 0;
        for k = 0:31
            r = r+1;
            spread(r,:) = [mod(k*7,16) mod(k*11+3,16) mod(k,2)];
        end

        V = unique([base; spread],'rows','stable');

    otherwise
        error('cfg.vectorMode must be ''all'' or ''stress''.');

end

end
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
