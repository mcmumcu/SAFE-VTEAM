%% ========================================================================
%  NOMINAL MAGIC 1-BIT FULL ADDER -- VOLTAGE SWEEP
%
%  Same engine, schedule, acceptance bands and exact initialization as
%  full_adder_joint_corner_analysis_final.m, applied to the NOMINAL device:
%
%   - at each voltage V of the grid, the compute pulse is the gate-level
%     nominal pulse T_nom(V): the slowest crossing over NOT, NOR2, NOR3 and
%     every switching pattern, with logic-1 operands at the edge of the
%     write band (band-edge operands, as in the joint-corner analysis),
%     Richardson-converged (2*T_fine - T_base) and rounded up to 0.1 ps;
%   - the full Talati schedule is run for all 8 input vectors at (V, T_nom)
%     with real state propagation, and V is valid if all 8 pass;
%   - the nominal FA window is the set of valid voltages; the operating
%     point follows the same 15 % guard rule as the joint-corner analysis,
%     rounded down to the grid;
%   - the selected point is re-run with all step limits halved;
%   - the voltages in cfg.Vcheck (gate-level nominal optimum, and the
%     reference 1.0 V) are reported case by case.
%
%  No timing factor is applied. Band-edge operands cover every state a
%  preceding operation can leave, so T_nom(V) needs no allowance for
%  "states inside the band but not at the endpoint".
%% ========================================================================

clc; clear; close all;

%% ---------------- configuration -----------------------------------------
cfg.Vgrid       = 0.70:0.01:1.90;   % compute amplitude grid (V)
cfg.Vcheck      = [1.81 1.00];      % reported case by case (gate-level nominal optimum, reference amplitude)
cfg.guardFrac   = 0.15;             % fraction of the window width below the top edge
cfg.topRes      = 1e-13;            % rounding of the pulse (0.1 ps)
cfg.programInputs = false;          % inputs preloaded at their ideal endpoints
cfg.tag         = 'nominal_sweep';

%% ---------------- nominal VTEAM device ----------------------------------
p0.Ron = 1e3;      p0.Roff = 300e3;
p0.von = 1.5;      p0.voff = -0.3;
p0.alphaon = 4;    p0.alphaoff = 4;
p0.kon = -216.2;   p0.koff = 0.091;
p0.won = 0;        p0.woff = 3e-9;
p0.deltav = 0.1;   p0.pwin = 10;

%% ---------------- switches and numerics (base resolution) ---------------
sw.Ron_on = 2;  sw.nSwitch = 2;  sw.Rseries = sw.Ron_on*sw.nSwitch;

num.dt_max   = 0.5e-12;
num.dt_min   = 1e-16;
num.slewFrac = 0.01;
num.tauFrac  = 0.05;
num.bandFrac = 1e-3;      % write band, fraction of the target endpoint
num.holdFrac = 1e-2;      % retention band, fraction of the stored endpoint
num.Ilimit   = inf;
num.budget   = 10e-9;     % gate-level crossing budget

numF = num;               % all four step limits halved
numF.dt_max = num.dt_max/2;   numF.dt_min = num.dt_min/2;
numF.slewFrac = num.slewFrac/2;  numF.tauFrac = num.tauFrac/2;

%% ---------------- exact initialization (as in the joint-corner study) ---
prog.Vset   = +3.0;   prog.Tset   = 0.1148e-9;
prog.Vreset = -2.5;   prog.Treset = 0.7172e-9;
prog.residualTol = 0.01;

SCH = talatiSchedule();

fprintf('\n===============================================================\n');
fprintf(' NOMINAL MAGIC FULL ADDER -- VOLTAGE SWEEP\n');
fprintf('===============================================================\n');
fprintf(' preset          : %+5.2f V / %.4f ns (exact initialization)\n', prog.Vset, prog.Tset*1e9);
fprintf(' grid            : %.2f ... %.2f V, step %.0f mV\n', cfg.Vgrid(1), cfg.Vgrid(end), ...
        1e3*(cfg.Vgrid(2)-cfg.Vgrid(1)));
fprintf(' compute pulse   : gate-level nominal T(V), band-edge operands, converged,\n');
fprintf('                   rounded up to %.2g ps, no timing factor\n', cfg.topRes*1e12);
fprintf(' bands           : write %.2f %% / retention %.2f %% of the endpoint\n', ...
        100*num.bandFrac, 100*num.holdFrac);

%% ---------------- sweep --------------------------------------------------
nV = numel(cfg.Vgrid);
S.V = cfg.Vgrid(:);
S.Tg = nan(nV,1);  S.Tbase = nan(nV,1);  S.who = repmat({''},nV,1);
S.nValid = zeros(nV,1);  S.minMargin = nan(nV,1);
S.EcMean = nan(nV,1);  S.EcMax = nan(nV,1);  S.EiMean = nan(nV,1);
S.firstFail = repmat({''},nV,1);
tAll = tic;
for iV = 1:nV
    V = cfg.Vgrid(iV);
    [Tg, Tb, who] = nominalPulse(p0, sw, num, numF, V, cfg.topRes);
    S.Tg(iV) = Tg;  S.Tbase(iV) = Tb;  S.who{iV} = who;
    if ~isfinite(Tg), S.firstFail{iV} = 'gate did not switch within the budget'; continue; end
    comp.Vapp = V;  comp.T = Tg;  comp.Tprim = Tg;
    R = runVectors(p0, sw, num, prog, comp, SCH, cfg);
    S.nValid(iV) = sum(R.ok);  S.minMargin(iV) = min(R.margin);
    S.EcMean(iV) = mean(R.Ec);  S.EcMax(iV) = max(R.Ec);  S.EiMean(iV) = mean(R.Ei);
    bad = find(~R.ok, 1);
    if ~isempty(bad)
        S.firstFail{iV} = sprintf('ABC=%s cycle %d: %s', R.lbl{bad}, R.cycle(bad), R.reason{bad});
    end
end
fprintf('\n sweep done in %.1f s\n', toc(tAll));

fprintf('\n   V [V]   T_nom [ps]  set by   valid  min margin   E_comp mean/max [fJ]\n');
for iV = 1:nV
    fprintf('  %6.2f  %10.1f  %-6s  %d/8   %9.3f %%   %8.2f / %8.2f   %s\n', ...
        S.V(iV), S.Tg(iV)*1e12, S.who{iV}, S.nValid(iV), 100*S.minMargin(iV), ...
        S.EcMean(iV)*1e15, S.EcMax(iV)*1e15, S.firstFail{iV});
end

%% ---------------- window and operating point -----------------------------
ok = S.nValid == 8;
runs = contiguousRuns(S.V, ok);
fprintf('\n nominal FA window(s):');
if isempty(runs), fprintf(' none\n'); else
    for r = 1:size(runs,1), fprintf(' [%.2f, %.2f] V', runs(r,1), runs(r,2)); end
    fprintf('\n');
end

if ~isempty(runs)
    % widest run carries the operating point
    [~, ir] = max(runs(:,2) - runs(:,1));
    lo = runs(ir,1);  hi = runs(ir,2);
    Vg = hi - cfg.guardFrac*(hi - lo);
    dV = cfg.Vgrid(2) - cfg.Vgrid(1);
    Vsel = round(1e10*floor(Vg/dV + 1e-9)*dV)/1e10;
    Vsel = max(Vsel, lo);
    iSel = find(abs(S.V - Vsel) < 1e-9, 1);
    fprintf(' guard rule     : %.2f - %.2f x (%.2f - %.2f) = %.4f V -> %.2f V\n', ...
            hi, cfg.guardFrac, hi, lo, Vg, Vsel);
    comp.Vapp = Vsel;  comp.T = S.Tg(iSel);  comp.Tprim = comp.T;
    Rb = runVectors(p0, sw, num,  prog, comp, SCH, cfg);
    Rf = runVectors(p0, sw, numF, prog, comp, SCH, cfg);
    fprintf('\n SELECTED NOMINAL POINT: %.2f V / %.4f ns\n', Vsel, comp.T*1e9);
    fprintf('   compute latency (12 cycles) : %.4f ns\n', 12*comp.T*1e9);
    fprintf('   total latency (preset + 12) : %.4f ns\n', (prog.Tset + 12*comp.T)*1e9);
    for rr = {Rb, Rf; 'base', 'fine'}
        R = rr{1};
        fprintf('   %-4s : %d/8 valid, min margin %.3f %% of the band, E_comp mean %.2f fJ, max %.2f fJ,\n', ...
            rr{2}, sum(R.ok), 100*min(R.margin), mean(R.Ec)*1e15, max(R.Ec)*1e15);
        fprintf('          E_init mean %.2f fJ, E_total mean %.2f fJ\n', ...
            mean(R.Ei)*1e15, mean(R.Ei + R.Ec)*1e15);
    end
    fprintf('   refinement: mean compute energy %+.3f %%, min margin %+.4f points\n', ...
        100*(mean(Rf.Ec)/mean(Rb.Ec) - 1), 100*(min(Rf.margin) - min(Rb.margin)));
    S.sel = struct('V',Vsel,'T',comp.T,'base',Rb,'fine',Rf);
end

%% ---------------- reported voltages --------------------------------------
for Vc = cfg.Vcheck
    iC = find(abs(S.V - Vc) < 1e-9, 1);
    if isempty(iC) || ~isfinite(S.Tg(iC)), continue; end
    comp.Vapp = Vc;  comp.T = S.Tg(iC);  comp.Tprim = comp.T;
    R = runVectors(p0, sw, num, prog, comp, SCH, cfg);
    fprintf('\n CHECK %.2f V / %.4f ns : %d/8 valid\n', Vc, comp.T*1e9, sum(R.ok));
    for k = 1:8
        if R.ok(k)
            fprintf('   ABC=%s  valid, margin %.3f %%\n', R.lbl{k}, 100*R.margin(k));
        else
            fprintf('   ABC=%s  FAIL cycle %d: %s\n', R.lbl{k}, R.cycle(k), R.reason{k});
        end
    end
end

%% ---------------- save ----------------------------------------------------
save(sprintf('full_adder_%s.mat', cfg.tag), 'S', 'cfg', 'p0', 'num', 'prog', 'sw');
fid = fopen(sprintf('full_adder_%s.csv', cfg.tag), 'w');
fprintf(fid, 'V,Tnom_ps,setBy,nValid,minMargin_pct,EcompMean_fJ,EcompMax_fJ,EinitMean_fJ,firstFail\n');
for iV = 1:nV
    fprintf(fid, '%.2f,%.4f,%s,%d,%.6f,%.4f,%.4f,%.4f,"%s"\n', S.V(iV), S.Tg(iV)*1e12, ...
        S.who{iV}, S.nValid(iV), 100*S.minMargin(iV), S.EcMean(iV)*1e15, ...
        S.EcMax(iV)*1e15, S.EiMean(iV)*1e15, S.firstFail{iV});
end
fclose(fid);
fprintf('\n saved full_adder_%s.mat / .csv\n', cfg.tag);


%% ========================================================================
%  EIGHT VECTORS AT ONE OPERATING POINT
%% ========================================================================
function R = runVectors(p, sw, num, prog, comp, SCH, cfg)
R.ok = false(8,1);  R.margin = nan(8,1);  R.Ec = nan(8,1);  R.Ei = nan(8,1);
R.cycle = zeros(8,1);  R.reason = cell(8,1);  R.lbl = cell(8,1);
for iv = 1:8
    A = bitget(iv-1,3);  B = bitget(iv-1,2);  C = bitget(iv-1,1);
    rr = runFullAdderCase(A,B,C,p,sw,num,prog,comp,SCH,cfg,false);
    R.ok(iv) = rr.ok;  R.margin(iv) = rr.minMargin;
    R.Ec(iv) = rr.EcomputeDev;  R.Ei(iv) = rr.EinitDev;
    R.cycle(iv) = rr.failCycle;  R.reason{iv} = rr.failReason;
    R.lbl{iv} = sprintf('%d%d%d', A, B, C);
end
end

%% ========================================================================
%  GATE-LEVEL NOMINAL PULSE AT ONE VOLTAGE
%% ========================================================================
function [Tg, Tb, who] = nominalPulse(p, sw, num, numF, V, res)
% Slowest crossing over NOT/NOR2/NOR3 and every switching pattern, with
% logic-1 operands at Ron*(1+bandFrac). Richardson value per pattern.
Tc = -inf;  Tb = -inf;  who = '';
names = {'NOT','NOR2','NOR3'};
for N = 1:3
    for k = 1:N
        tb = gateCross(N, k, p, sw, num,  V);
        tf = gateCross(N, k, p, sw, numF, V);
        if ~isfinite(tb) || ~isfinite(tf), Tg = nan; Tb = nan; who = names{N}; return; end
        tc = 2*tf - tb;
        if tc > Tc, Tc = tc; who = names{N}; end
        Tb = max(Tb, tb);
    end
end
Tg = ceil(Tc/res - 1e-9)*res;
end

function tc = gateCross(N, k, p, sw, num, V)
% Same integrator and step control as runGate in the joint-corner script:
% k logic-1 operands at the write-band edge, N-k at Roff, output from Ron.
Ron = p.Ron;  Rrng = p.Roff - p.Ron;  won = p.won;  woff = p.woff;  wspan = woff - won;
x = woff*ones(N,1);
x(1:k) = won + num.bandFrac*(Ron/Rrng)*wspan;
xo = won;  R0min = p.Roff*(1 - num.bandFrac);
t = 0;  tc = NaN;  Rprev = Ron;  dx = zeros(N,1);
while t < num.budget
    r = Ron + Rrng*min(max((x - won)/wspan, 0), 1);
    rin = 1/sum(1./r);
    ro = Ron + Rrng*min(max((xo - won)/wspan, 0), 1);
    I = V/(sw.Rseries + rin + ro);  vin = I*rin;  vout = I*ro;
    slew = 0;
    if vin > p.von
        for i = 1:N, dx(i) = dxdt(vin, x(i), p); end
        slew = max(abs(dx));
    else
        dx(:) = 0;
    end
    dxo_ = dxdt(-vout, xo, p);  ado = abs(dxo_);
    if ado > slew, slew = ado; end
    if slew == 0, return; end
    h = num.dt_max;
    hs = num.slewFrac*wspan/slew;  if hs < h, h = hs; end
    if ado > 0
        dist = abs(xo - woff);
        if dist > 0, ht = num.tauFrac*dist/ado; if ht < h, h = ht; end, end
    end
    if h < num.dt_min, h = num.dt_min; end
    if h > num.budget - t, h = num.budget - t; end
    x  = min(max(x + dx*h, won), woff);
    xo = min(max(xo + dxo_*h, won), woff);
    t = t + h;
    ro2 = Ron + Rrng*min(max((xo - won)/wspan, 0), 1);
    if Rprev < R0min && ro2 >= R0min
        tc = (t - h) + h*(R0min - Rprev)/max(ro2 - Rprev, eps);
        return
    end
    Rprev = ro2;
end
end

function runs = contiguousRuns(V, ok)
runs = zeros(0,2);  ok = ok(:);  V = V(:);
k = 1;
while k <= numel(ok)
    if ok(k)
        j = k;
        while j < numel(ok) && ok(j+1), j = j + 1; end
        runs(end+1,:) = [V(k) V(j)]; %#ok<AGROW>
        k = j + 1;
    else
        k = k + 1;
    end
end
end

%% ========================================================================
%  FULL-ADDER ENGINE (copied unchanged from full_adder_joint_corner_analysis_final.m)
%% ========================================================================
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
