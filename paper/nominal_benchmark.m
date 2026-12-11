%% ========================================================================
%  NOMINAL MAGIC BENCHMARK FOR NOT, NOR2 AND NOR3
%
%  Produces the nominal MAGIC comparison of the article.
%  Nominal VTEAM parameters only: no corners, no statistics. Two questions
%  are answered for each primitive.
%
%  (a) Does the reference operating point of 1.0 V / 1.3 ns work in this
%      model, and at what energy? The reference reports it for its own
%      VTEAM profile; whether it transfers to the profile used here is an
%      empirical question, and a negative answer reflects a difference
%      between the device models.
%
%  (b) What is the nominal-optimal operating point of this model, found by
%      the same per-voltage procedure used for the corner analysis:
%      minimum common duration over the switching patterns at each
%      voltage, all patterns re-validated at that duration, and the valid
%      point of minimum average compute energy selected?
%
%  CONVENTIONS, kept identical to the rest of the study
%      write band     bandFrac of the target endpoint on a freshly written
%                     output: R <= Ron*(1+bandFrac), R >= Roff*(1-bandFrac)
%      retention band holdFrac of the stored endpoint on a stored operand
%      energy         memristor only; the series switch resistance enters
%                     the current solution but not the integral
%      patterns       for NOR_N only the number k of logic-1 inputs is
%                     distinguishable, so the 2^N rows collapse to N+1
%                     classes of multiplicity nchoosek(N,k)
%
%  SAME DEFINITIONS AS THE JOINT-CORNER STUDY
%      budget         10 ns, as in magic_logic_corner_analysis.m
%      operands       num.operandState = 'bandEdge': switching patterns start
%                     with logic-1 operands at Ron*(1+bandFrac); the hold
%                     pattern is evaluated with logic-0 operands at Roff and
%                     at Roff*(1-bandFrac)
%      pulse          Richardson value 2*T(h/2) - T(h) of the slowest pattern,
%                     rounded up to num.topRes (0.1 ps); the same pulse
%                     definition as T_op and as full_adder_nominal_sweep.m
%  A relaxed-band check of the reference amplitude is appended: the NOR2
%  duration at 1.0 V for write bands of 0.1, 1, 5 and 10 %, with IDEAL
%  operands so that only the band changes.
%
%  The script prints the table and writes table_nominal_benchmark.tex.
% ========================================================================

clc; clear; close all;

%% ---------------- nominal VTEAM device ----------------------------------
p.Ron = 1e3;      p.Roff = 300e3;
p.von = 1.5;      p.voff = -0.3;
p.alphaon = 4;    p.alphaoff = 4;
p.kon = -216.2;   p.koff = 0.091;
p.won = 0;        p.woff = 3e-9;
p.deltav = 0.1;   p.pwin = 10;

sw.Rseries = 4;                 % two conducting switches at 2 ohm

num.dt_max   = 0.5e-12;
num.dt_min   = 1e-16;
num.slewFrac = 0.01;
num.tauFrac  = 0.05;
num.bandFrac = 1e-3;            % freshly written output, fraction of its endpoint
num.holdFrac = 1e-2;            % stored operands, fraction of their endpoint
num.budget   = 10e-9;           % ceiling when searching for T*(V) (as in the joint study)
num.operandState = 'bandEdge';  % 'bandEdge' (as in the joint study) | 'ideal'
num.topRes   = 1e-13;           % pulse rounding, 0.1 ps
num.converge = true;            % Richardson pulse (base + halved step limits)
num = setOperands(num);
relaxBands = [1e-3 1e-2 5e-2 1e-1];   % relaxed-band check at the reference V

%% ---------------- reference and sweep -----------------------------------
ref.V = 1.0;
ref.T = 1.3e-9;

Vsweep = (0.70 : 0.01 : 2.00).';

FANIN = [1 2 3];
NAME  = {'NOT','NOR2','NOR3'};

fprintf('\n===============================================================\n');
fprintf(' NOMINAL MAGIC BENCHMARK (no corners)\n');
fprintf('===============================================================\n');
fprintf(' reference point : %.3f V / %.3f ns\n',ref.V,ref.T*1e9);
fprintf(' write band      : %.2f %% of the target endpoint\n',100*num.bandFrac);
fprintf(' retention band  : %.2f %% of the stored endpoint\n',100*num.holdFrac);
fprintf(' operands        : %s; pulse converged, rounded up to %.2g ps; budget %.0f ns\n', ...
    num.operandState,num.topRes*1e12,num.budget*1e9);
fprintf(' sweep           : %.2f to %.2f V in %.0f mV steps\n\n', ...
    Vsweep(1),Vsweep(end),1000*(Vsweep(2)-Vsweep(1)));

R = struct([]);

for ig = 1:numel(FANIN)

    N = FANIN(ig);

    % ---- (a) the reference operating point ----------------------------
    a = evaluateAtFixedPulse(N,p,sw,num,ref.V,ref.T);

    % ---- minimum duration this model needs at the reference voltage ----
    Tneed = minCommonDuration(N,p,sw,num,ref.V);

    % ---- (b) nominal optimum ------------------------------------------
    b = sweepNominal(N,p,sw,num,Vsweep);

    R(ig).name   = NAME{ig};
    R(ig).ref    = a;
    R(ig).Tneed  = Tneed;
    R(ig).opt    = b;

    fprintf('---------------------------------------------------------------\n');
    fprintf(' %s\n',NAME{ig});
    fprintf('---------------------------------------------------------------\n');

    fprintf('  at the reference point %.2f V / %.3f ns:\n',ref.V,ref.T*1e9);
    if a.valid
        fprintf('    valid;  E_avg = %8.3f fJ   E_worst = %8.3f fJ\n', ...
            a.Eavg*1e15,a.Eworst*1e15);
    else
        fprintf('    NOT valid: %s\n',a.why);
    end

    if isfinite(Tneed)
        fprintf('    duration this model requires at %.2f V : %.4f ns\n', ...
            ref.V,Tneed*1e9);
    else
        fprintf('    this model does not complete at %.2f V within %.1f ns\n', ...
            ref.V,num.budget*1e9);
    end

    if isempty(b.Vopt)
        fprintf('  no valid nominal operating point in the sweep\n');
    else
        fprintf('  nominal valid window : [%.2f, %.2f] V\n',b.Vlo,b.Vhi);
        fprintf('  nominal optimum      : %.2f V / %.4f ns\n', ...
            b.Vopt,b.Topt*1e9);
        fprintf('    E_avg = %8.3f fJ   E_worst = %8.3f fJ\n', ...
            b.Eavg*1e15,b.Eworst*1e15);
        if abs(b.Vopt-b.Vhi) < 1e-9
            fprintf(['    NOTE: the optimum sits on the upper edge of the\n' ...
                     '          valid window, so it is set by the disturb\n' ...
                     '          boundary rather than by an interior minimum.\n']);
        end
    end
    fprintf('\n');

end

writeLatexTable(R,ref,num);

fprintf('Wrote table_nominal_benchmark.tex\n');

% ---- relaxed-band check at the reference amplitude (NOR2, ideal operands)
fprintf('\n---------------------------------------------------------------\n');
fprintf(' RELAXED WRITE BAND AT %.2f V (NOR2, ideal operands)\n',ref.V);
fprintf('---------------------------------------------------------------\n');
for b = relaxBands
    nb = num;  nb.bandFrac = b;  nb.operandState = 'ideal';  nb = setOperands(nb);
    Tb = minCommonDuration(2,p,sw,nb,ref.V);
    fprintf('  write band %5.1f %% : %.4f ns  (reference %.1f ns)\n', ...
        100*b,Tb*1e9,ref.T*1e9);
end


%% ========================================================================
%  ONE GATE AT A FIXED VOLTAGE AND FIXED PULSE
%% ========================================================================
function a = evaluateAtFixedPulse(N,p,sw,num,V,T)

[kList,mult] = patternClasses(N);

a.valid = true;
a.why   = '';
Ecls    = nan(numel(kList),1);

for i = 1:numel(kList)

    % switching patterns: logic-0 operands at Roff; hold pattern: at both
    % ends of the write band (worst of the two, as in the joint study)
    if kList(i) == 0, x0list = num.x0offHold; else, x0list = 0; end
    s = [];
    for x0 = x0list
        nn = num;  nn.x0off = x0;
        si = runGateNominal(N,kList(i),p,sw,nn,V,T);
        if isempty(s), s = si;
        else
            s.inputsHeld = s.inputsHeld && si.inputsHeld;
            s.held1 = s.held1 && si.held1;
            s.E = max(s.E, si.E);
        end
    end

    if ~s.inputsHeld
        a.valid = false;
        a.why = sprintf('stored operand left its band (k = %d)',kList(i));
        break
    end

    % Whether the output reaches its band is judged on the converged
    % crossing time, the same quantity that defines the pulse: a fixed-step
    % replay can over- or under-estimate the crossing by ~0.1 ps depending
    % on the step control, which decides pass/fail for a zero-margin pulse.
    if s.mustSwitch
        if num.converge
            reached = crossConverged(N,kList(i),p,sw,num,V) <= T*(1 + 1e-12);
        else
            reached = s.reached;
        end
    else
        reached = true;
    end
    if s.mustSwitch && ~reached
        a.valid = false;
        a.why = sprintf(['output did not reach the logic-0 band ' ...
                         'within the pulse (k = %d)'],kList(i));
        break
    end

    if ~s.mustSwitch && ~s.held1
        a.valid = false;
        a.why = 'output did not hold logic 1 for the all-zero pattern';
        break
    end

    Ecls(i) = s.E;

end

if a.valid
    a.Eavg   = sum(Ecls.*mult)/sum(mult);
    a.Eworst = max(Ecls);
else
    a.Eavg = nan; a.Eworst = nan;
end

end


%% ========================================================================
%  MINIMUM COMMON DURATION AT ONE VOLTAGE
%% ========================================================================
function T = minCommonDuration(N,p,sw,num,V)
% Slowest switching pattern decides. Returns Inf if any of them fails to
% cross within the budget. With num.converge the crossing time of each
% pattern is the Richardson value 2*T(h/2) - T(h), and the result is
% rounded up to num.topRes, exactly as T_op in the joint-corner study.

T = 0;
for k = 1:N
    t = crossConverged(N,k,p,sw,num,V);
    if ~isfinite(t), T = inf; return; end
    T = max(T,t);
end
if num.converge
    T = ceil(T/num.topRes - 1e-9)*num.topRes;
end

end


function t = crossConverged(N,k,p,sw,num,V)
% Crossing time of switching pattern k: base step limits, or (num.converge)
% the Richardson value 2*T(h/2) - T(h). Inf if the output does not reach
% its band within the budget.
num.x0off = 0;
s = runGateNominal(N,k,p,sw,num,V,num.budget,true);
if ~isfinite(s.tCross), t = inf; return; end
t = s.tCross;
if num.converge
    numF = num;
    numF.dt_max = num.dt_max/2;   numF.dt_min = num.dt_min/2;
    numF.slewFrac = num.slewFrac/2;  numF.tauFrac = num.tauFrac/2;
    sF = runGateNominal(N,k,p,sw,numF,V,num.budget,true);
    if ~isfinite(sF.tCross), t = inf; return; end
    t = 2*sF.tCross - s.tCross;
end
end


function num = setOperands(num)
switch lower(num.operandState)
    case 'bandedge'
        num.x1off = num.bandFrac;  num.x0offHold = [0 num.bandFrac];
    case 'ideal'
        num.x1off = 0;             num.x0offHold = 0;
    otherwise
        error('num.operandState must be ''bandEdge'' or ''ideal''.');
end
num.x0off = 0;
end


%% ========================================================================
%  NOMINAL VOLTAGE SWEEP
%% ========================================================================
function b = sweepNominal(N,p,sw,num,Vsweep)

nV = numel(Vsweep);

Tv    = nan(nV,1);
Eavg  = nan(nV,1);
Ewst  = nan(nV,1);
valid = false(nV,1);

for i = 1:nV

    V = Vsweep(i);

    T = minCommonDuration(N,p,sw,num,V);
    if ~isfinite(T), continue; end

    a = evaluateAtFixedPulse(N,p,sw,num,V,T);

    if a.valid
        valid(i) = true;
        Tv(i)    = T;
        Eavg(i)  = a.Eavg;
        Ewst(i)  = a.Eworst;
    end

end

b.V = Vsweep; b.T = Tv; b.Eavg = Eavg; b.Eworst = Ewst; b.valid = valid;

if ~any(valid)
    b.Vopt = []; b.Topt = []; b.Vlo = nan; b.Vhi = nan;
    b.Eavg = nan; b.Eworst = nan;
    return
end

b.Vlo = min(Vsweep(valid));
b.Vhi = max(Vsweep(valid));

e = Eavg; e(~valid) = inf;
[~,k] = min(e);

b.Vopt   = Vsweep(k);
b.Topt   = Tv(k);
b.Eavg   = Eavg(k);
b.Eworst = Ewst(k);

end


%% ========================================================================
%  MAGIC GATE, NOMINAL, IDEAL INITIAL STATES
%% ========================================================================
function s = runGateNominal(N,k,p,sw,num,V,Tstop,stopAtCross)
% k inputs at logic 1, N-k at logic 0; output preset to Ron. Logic-1
% operands start at Ron*(1+num.x1off), logic-0 operands at
% Roff*(1-num.x0off) (both 0 for ideal operands).
% Input devices see +vin, the output sees -vout.

if nargin < 8, stopAtCross = false; end

won = p.won; woff = p.woff; wspan = woff-won;
rng = p.Roff-p.Ron;

R1max  = p.Ron *(1 + num.bandFrac);      % output still logic 1
R0min  = p.Roff*(1 - num.bandFrac);      % output has reached logic 0
RonH   = p.Ron *(1 + num.holdFrac);      % stored 1 retained
RoffH  = p.Roff*(1 - num.holdFrac);      % stored 0 retained

lvl = [ones(1,k) zeros(1,N-k)];
x   = zeros(1,N);
for i = 1:N
    if lvl(i) == 1, x(i) = won  + num.x1off*(p.Ron/rng)*wspan;
    else,           x(i) = woff - num.x0off*(p.Roff/rng)*wspan; end
end
xo = won;

mustSwitch = (k >= 1);

t = 0; E = 0; tCross = nan; held = true; held1 = true;
Rprev = memR(xo,p);

while t < Tstop

    r = arrayfun(@(v) memR(v,p), x);
    rin = 1/sum(1./r);
    ro  = memR(xo,p);

    I    = V/(sw.Rseries + rin + ro);
    vin  = I*rin;
    vout = I*ro;

    d  = arrayfun(@(v) dxdt(vin,v,p), x);
    dxo = dxdt(-vout,xo,p);

    slew = max([abs(d) abs(dxo)]);

    P = abs(vout*I);
    for i = 1:N
        P = P + abs(vin*(vin/r(i)));
    end

    if slew == 0
        E = E + P*(Tstop-t);
        break
    end

    h = num.dt_max;
    h = min(h, num.slewFrac*wspan/slew);

    dist = min(abs(xo-won),abs(woff-xo));
    if abs(dxo) > 0 && dist > 0
        h = min(h, num.tauFrac*dist/abs(dxo));
    end

    h = max(h,num.dt_min);
    h = min(h,Tstop-t);
    if h <= 0, break; end

    E = E + P*h;

    x  = min(max(x + d*h, won), woff);
    xo = min(max(xo + dxo*h, won), woff);
    t  = t + h;

    Rnew = memR(xo,p);

    if mustSwitch && isnan(tCross) && Rprev < R0min && Rnew >= R0min
        tCross = (t-h) + h*(R0min-Rprev)/max(Rnew-Rprev,eps);
        if stopAtCross, break; end
    end
    Rprev = Rnew;

    % retention of the stored operands
    for i = 1:N
        ri = memR(x(i),p);
        if lvl(i) == 1 && ri > RonH,  held = false; end
        if lvl(i) == 0 && ri < RoffH, held = false; end
    end

    if ~mustSwitch && Rnew > R1max, held1 = false; end

end

s.E          = E;
s.tCross     = tCross;
s.reached    = (memR(xo,p) >= R0min);
s.held1      = held1;
s.inputsHeld = held;
s.mustSwitch = mustSwitch;

end


%% ========================================================================
%  HELPERS
%% ========================================================================
function [kList,mult] = patternClasses(N)
kList = (0:N).';
mult  = arrayfun(@(k) nchoosek(N,k), kList);
end


function dx = dxdt(Vm,x,p)
s = min(max((x-p.won)/(p.woff-p.won),0),1);
if Vm > p.von
    dx = (1-(s-1)^(2*p.pwin))*smoothGT(Vm,p.von-p.deltav,p.von) ...
         *p.kon*((Vm/p.von)-1)^p.alphaon;
elseif Vm < p.voff
    dx = (1-s^(2*p.pwin))*smoothLT(Vm,p.voff,p.voff+p.deltav) ...
         *p.koff*((Vm/p.voff)-1)^p.alphaoff;
else
    dx = 0;
end
end

function y = smoothGT(v,vL,vH)
if v <= vL, y = 0; elseif v >= vH, y = 1;
else, u = (v-vL)/(vH-vL); y = u^2*(3-2*u); end
end

function y = smoothLT(v,vL,vH)
if v <= vL, y = 1; elseif v >= vH, y = 0;
else, u = (v-vL)/(vH-vL); y = 1-u^2*(3-2*u); end
end

function R = memR(x,p)
s = min(max((x-p.won)/(p.woff-p.won),0),1);
R = p.Ron + (p.Roff-p.Ron)*s;
end


%% ========================================================================
%  LATEX EMITTER
%% ========================================================================
function writeLatexTable(R,ref,num)

fid = fopen('table_nominal_benchmark.tex','w');
if fid < 0, warning('cannot write the table'); return; end

fprintf(fid,'%% Generated by nominal_benchmark.m -- do not edit by hand.\n');
fprintf(fid,['%% Nominal VTEAM parameters, write band %.2f %%, ' ...
             'retention band %.2f %% of the endpoint,\n%% %s operands, ' ...
             'converged pulse rounded up to %.2g ps, budget %.0f ns.\n\n'], ...
             100*num.bandFrac,100*num.holdFrac,num.operandState, ...
             num.topRes*1e12,num.budget*1e9);

fprintf(fid,'\\begin{tabular}{lccccc}\n\\toprule\n');
fprintf(fid,['Gate & Reference $V_{0}/T$ & This model at & ' ...
             'Nominal optimum & $E_{\\mathrm{avg}}$ & ' ...
             '$E_{\\mathrm{worst}}$\\\\\n']);
fprintf(fid,[' & & reference $V_{0}/T$ & $V/T$ & (fJ) & (fJ)\\\\\n' ...
             '\\midrule\n']);

for i = 1:numel(R)

    r = R(i);

    if r.ref.valid
        col3 = sprintf('valid, $E_{\\mathrm{avg}}=%.2f$~fJ',r.ref.Eavg*1e15);
    elseif isfinite(r.Tneed)
        col3 = sprintf('invalid; needs %.4f~ns at %.2f~V', ...
            r.Tneed*1e9,ref.V);
    else
        col3 = sprintf('invalid; no completion at %.2f~V',ref.V);
    end

    if isempty(r.opt.Vopt)
        fprintf(fid,'%s & $%.1f$~V / $%.1f$~ns & %s & no valid point & --- & ---\\\\\n', ...
            r.name,ref.V,ref.T*1e9,col3);
    else
        fprintf(fid,'%s & $%.1f$~V / $%.1f$~ns & %s & $%.2f$~V / $%.4f$~ns & %.2f & %.2f\\\\\n', ...
            r.name,ref.V,ref.T*1e9,col3, ...
            r.opt.Vopt,r.opt.Topt*1e9, ...
            r.opt.Eavg*1e15,r.opt.Eworst*1e15);
    end

end

fprintf(fid,'\\bottomrule\n\\end{tabular}\n');
fclose(fid);

end
