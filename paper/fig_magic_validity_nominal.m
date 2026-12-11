function fig_magic_validity_nominal
% FIG_MAGIC_VALIDITY_NOMINAL  Fig. 4 (fig_magic_validity.pdf):
% validity conditions of MAGIC NOR2 at nominal parameters.
%
%   (a) output trajectory of the governing k = 1 switching pattern
%   (b) operand and output-hold states in the all-zero pattern
%   (c) initial voltage division versus V0
%   (d) voltage-resolved common pulse T*(V0) and the admitted interval
%
% Solver, acceptance bands and step limits are those of the paired-family
% scripts (fig_nor_tolerance_summary.m, sim_nor): adaptive explicit Euler,
% event step onto the write boundary, retention checked after every step.
% Nominal device only.
% Bands are fractions of the target endpoint and operands start at the
% edge of the write band, as in magic_logic_corner_analysis.m and
% fig_nor_tolerance_summary.m (cfg.bandRef / cfg.operandState).

%% ---------------- configuration ----------------------------------------
cfg.fanIn     = 2;
cfg.Tmax      = 10e-9;      % compute budget
cfg.logicFrac = 1e-3;       % write band  (fraction of the target endpoint)
cfg.holdFrac  = 1e-2;       % retention band
cfg.fracAbs   = 5e-3;  cfg.fracRel = 2e-2;
cfg.dtMax     = 0.5e-12;  cfg.dtMin = 1e-17;
cfg.Rsw       = 2;          % per switch, two in series
cfg.V0        = 0.70:0.01:2.20;
cfg.Vtraj     = [0.85 1.00 1.30 1.80];   % panel (a)
cfg.Vhold     = [1.30 1.80];             % panel (b)
% Panel (b) horizon: 'budget' = the full compute budget Tmax (shows how the
% operand is consumed when the pulse is held too long); 'pulse' = only the
% common pulse T*(V) issued at that amplitude.
cfg.holdHorizon = 'budget';
cfg.bandRef      = 'endpoint';   % 'endpoint' | 'span'
cfg.operandState = 'bandEdge';   % 'bandEdge' | 'ideal'
cfg.outFile   = 'fig_magic_validity.pdf';

p.Ron=1e3; p.Roff=300e3; p.von=1.5; p.voff=-0.3;
p.alphaon=4; p.alphaoff=4; p.kon=-216.2; p.koff=0.091;
p.won=0; p.woff=3e-9; p.pwin=10;
n = cfg.fanIn;

%% ---------------- voltage sweep (panel d) -------------------------------
nV = numel(cfg.V0);
Tstar = nan(1,nV);  code = zeros(1,nV);
for i = 1:nV
    [Tstar(i), code(i)] = nominalPoint(p,cfg,cfg.V0(i));
end
ok = code==0;
Vlo = min(cfg.V0(ok));  Vhi = max(cfg.V0(ok));
fprintf('NOR%d nominal admitted interval: [%.2f, %.2f] V\n',n,Vlo,Vhi);
fprintf('  below: code %d   above: code %d  (1 timeout, 2 retention, 3 hold, 4 output)\n', ...
    code(find(ok,1)-1), code(find(ok,1,'last')+1));

% amplitude at which the all-zero operand voltage reaches V_ON
Rpar0 = p.Roff/n;
Von_cross = p.von*(2*cfg.Rsw + Rpar0 + p.Ron)/Rpar0;

%% ---------------- figure ------------------------------------------------
fn = 'Times New Roman';  fs = 10;  fl = 9.5;        % axis / annotation font
fig = figure('Color','w','Units','centimeters','Position',[2 2 18 14]);
tl = tiledlayout(fig,2,2,'TileSpacing','compact','Padding','compact');
cols = [0.00 0.45 0.74; 0.85 0.33 0.10; 0.93 0.69 0.13; 0.49 0.18 0.56];
gry  = [0.35 0.35 0.35];
[R0min,R1max,~,H0] = bands(p,cfg);
txt = @(ax,x,y,s,varargin) text(ax,x,y,s,'FontName',fn,'FontSize',fl,varargin{:});

% (a) ---------------------------------------------------------------------
ax = nexttile(tl); hold(ax,'on');
plot(ax,[1e-3 1e1],[R0min R0min]/1e3,':','Color',gry,'LineWidth',1);
txt(ax,1.3e-3,R0min/1e3*0.80,'logic-0 band','Color',gry,'VerticalAlignment','top');
for j = 1:numel(cfg.Vtraj)
    V = cfg.Vtraj(j);
    tr = thinTrace(simNor(p,cfg,V,1,[],true), 400);
    tr.t = max(tr.t, 1e-12);
    plot(ax, tr.t*1e9, tr.Rout/1e3, 'LineWidth',1.6, 'Color',cols(j,:));
    k = find(tr.Rout >= 3e3, 1);       % label just right of the curve at 3 kOhm
    txt(ax, tr.t(k)*1e9*1.2, tr.Rout(k)/1e3, sprintf('%.2f V',V), ...
        'Color',cols(j,:), 'HorizontalAlignment','left');
end
set(ax,'XScale','log','YScale','log'); xlim(ax,[1e-3 1e1]); ylim(ax,[0.8 400]);
xlabel(ax,'t (ns)'); ylabel(ax,'R_{out} (k\Omega)');
title(ax,'(a) switching pattern, k = 1','FontWeight','normal');
styleAx(ax,fn,fs);

% (b) ---------------------------------------------------------------------
ax = nexttile(tl); hold(ax,'on');
Th = zeros(1,numel(cfg.Vhold));
for j = 1:numel(cfg.Vhold)
    if strcmp(cfg.holdHorizon,'budget'), Th(j) = cfg.Tmax;
    else, Th(j) = Tstar(abs(cfg.V0-cfg.Vhold(j))<1e-9); end
end
xr = [1e-3 1e2];
patch(ax,[xr(1) xr(2) xr(2) xr(1)],[p.Ron p.Ron R1max R1max]/1e3, ...
    [0.95 0.88 0.80],'EdgeColor','none');
patch(ax,[xr(1) xr(2) xr(2) xr(1)],[H0 H0 p.Roff p.Roff]/1e3, ...
    [0.86 0.93 0.86],'EdgeColor','none');
hb = gobjects(1,numel(cfg.Vhold)+2);
for j = 1:numel(cfg.Vhold)
    tr = thinTrace(simNor(p,cfg,cfg.Vhold(j),0,Th(j),true,true), 400);
    tr.t = max(tr.t, 1e-12);
    hb(j) = plot(ax, tr.t*1e9, tr.Rin/1e3, '-', 'LineWidth',1.6, 'Color',cols(j+1,:));
    plot(ax, tr.t*1e9, tr.Rout/1e3, '--', 'LineWidth',1.6, 'Color',cols(j+1,:));
end
hb(end-1) = plot(ax,nan,nan,'-','Color',gry,'LineWidth',1.2);
hb(end)   = plot(ax,nan,nan,'--','Color',gry,'LineWidth',1.2);
set(ax,'XScale','log','YScale','log','Layer','top'); xlim(ax,xr); ylim(ax,[0.8 400]);
legend(ax, hb, [compose('%.2f V',cfg.Vhold) {'operand','output'}], ...
    'Location','east','Box','off','FontName',fn,'FontSize',fl);
txt(ax,1.3e-3,H0/1e3*0.80,'operand retention band','VerticalAlignment','top');
txt(ax,1.3e-3,R1max/1e3*1.25,'output logic-1 band','VerticalAlignment','bottom');
xlabel(ax,'t (ns)'); ylabel(ax,'R (k\Omega)');
title(ax,'(b) hold pattern','FontWeight','normal');
styleAx(ax,fn,fs);

% (c) ---------------------------------------------------------------------
ax = nexttile(tl); hold(ax,'on');
Vg = cfg.V0;
vinHold = Vg*Rpar0/(2*cfg.Rsw + Rpar0 + p.Ron);
Rpar1 = 1/(1/p.Ron + (n-1)/p.Roff);
voutSw = Vg*p.Ron/(2*cfg.Rsw + Rpar1 + p.Ron);
plot(ax,[Vg(1) Vg(end)],[p.von p.von],':','Color',gry,'LineWidth',1);
plot(ax,[Vg(1) Vg(end)],abs(p.voff)*[1 1],':','Color',gry,'LineWidth',1);
plot(ax,Von_cross*[1 1],[0 2.5],'-','Color',[0.6 0.6 0.6],'LineWidth',0.8);
plot(ax, Vg, vinHold, 'LineWidth',1.6, 'Color',cols(1,:));
plot(ax, Vg, voutSw,  'LineWidth',1.6, 'Color',cols(2,:));
txt(ax,0.73,p.von+0.04,'V_{ON}','Color',gry,'VerticalAlignment','bottom');
txt(ax,2.17,abs(p.voff)-0.04,'|V_{OFF}|','Color',gry, ...
    'VerticalAlignment','top','HorizontalAlignment','right');
txt(ax,Von_cross+0.02,0.12,sprintf('%.2f V',Von_cross),'Color',gry);
txt(ax,1.05,1.75,'operand, hold pattern','Color',cols(1,:));
txt(ax,1.65,0.62,'output, k = 1','Color',cols(2,:));
xlim(ax,[Vg(1) Vg(end)]); ylim(ax,[0 2.5]);
xlabel(ax,'V_0 (V)'); ylabel(ax,'terminal voltage (V)');
title(ax,'(c) voltage division at t = 0','FontWeight','normal');
styleAx(ax,fn,fs);

% (d) ---------------------------------------------------------------------
ax = nexttile(tl); hold(ax,'on');
patch(ax,[Vlo Vhi Vhi Vlo],[1e-2 1e-2 1e3 1e3],[0.88 0.94 0.86],'EdgeColor','none');
Tplot = Tstar;  Tplot(code==1) = cfg.Tmax;      % timeout: pinned to budget
plot(ax,[cfg.V0(1) cfg.V0(end)],cfg.Tmax*1e9*[1 1],':','Color',gry,'LineWidth',1);
plot(ax, cfg.V0, Tplot*1e9, 'k-', 'LineWidth',1.7);
txt(ax,(Vlo+Vhi)/2,cfg.Tmax*1e9*1.3,'compute budget','Color',gry, ...
    'HorizontalAlignment','center','VerticalAlignment','bottom');
txt(ax,Vlo+0.035,0.012,'switch timeout','Rotation',90,'Color',gry);
txt(ax,Vhi+0.035,0.15,'operand disturb','Rotation',90,'Color',gry);
txt(ax,(Vlo+Vhi)/2,0.025,sprintf('admitted: [%.2f, %.2f] V',Vlo,Vhi), ...
    'HorizontalAlignment','center');
set(ax,'YScale','log','Layer','top'); ylim(ax,[1e-2 1e3]);
xlim(ax,[cfg.V0(1) cfg.V0(end)]);
xlabel(ax,'V_0 (V)'); ylabel(ax,'T^* (ns)');
title(ax,'(d) admitted amplitudes','FontWeight','normal');
styleAx(ax,fn,fs);

exportgraphics(fig, cfg.outFile, 'ContentType','vector','BackgroundColor','white');
fprintf('written %s\n', cfg.outFile);
end

%% ========================================================================
function [T, code] = nominalPoint(p,cfg,V)
% Common pulse over the switching patterns, then replay of every pattern
% (including the all-zero hold pattern) at that pulse.
n = cfg.fanIn;  T = NaN;  t = zeros(1,n);
for k = 1:n
    r = simNor(p,cfg,V,k,[],false);
    if r.fail, code = r.fail; return; end
    t(k) = r.tc;
end
T = max(t);
for k = 0:n
    if k==0, R0s = holdStarts(p,cfg); else, R0s = p.Roff; end
    for R0 = R0s
        r = simNor(p,cfg,V,k,T,false,false,R0);
        if r.fail, code = r.fail; return; end   % T kept for plotting
    end
end
code = 0;
end

function r = simNor(p,cfg,V,k,Tstop,keepTrace,noAbort,R0start)
% noAbort = true keeps integrating after a band violation (for plotting).
% R0start: start resistance of the logic-0 operands (default Roff).
if nargin < 7, noAbort = false; end
if nargin < 8 || isempty(R0start), R0start = p.Roff; end
% Port of sim_nor from fig_nor_tolerance_summary.m, with optional trace.
n = cfg.fanIn;  switching = k>0;
span = p.Roff-p.Ron;
[R0min,R1max,Hin1,Hin0] = bands(p,cfg);
bandState = (p.Roff-R0min)/span;   % output write band, fraction of the span
rtol = 64*eps(p.Roff);
search = isempty(Tstop);
Tend = cfg.Tmax;  if ~search, Tend = Tstop; end
levels = [true(1,k) false(1,n-k)];
x = [r2x(R0start,p)*ones(1,n) p.won];  x(levels) = r2x(oneStart(p,cfg),p);
t = 0;  tc = NaN;  fail = 0;
tt = [];  RR = [];
while true
    R = memR(x,p);  Rin = R(1:n);  Rout = R(end);
    if keepTrace, tt(end+1) = t; RR(end+1,:) = R; end %#ok<AGROW>
    if any(Rin(levels)>Hin1+rtol) || any(Rin(~levels)<Hin0-rtol)
        if fail==0, fail = 2; end
        if ~noAbort, break; end
    end
    if ~switching && Rout>R1max+rtol
        if fail==0, fail = 3; end
        if ~noAbort, break; end
    end
    reached = switching && Rout>=R0min-rtol;
    if reached && isnan(tc), tc = t; end
    if search && reached, break; end
    if t>=Tend, break; end
    Rpar = 1/sum(1./Rin);
    I = V/(Rpar+Rout+2*cfg.Rsw);
    vin = I*Rpar;  vout = -I*Rout;
    d = zeros(1,n+1);
    for j = 1:n, d(j) = dxdt(vin,x(j),p); end
    d(end) = dxdt(vout,x(end),p);
    if all(d==0), t = Tend; continue; end
    h = min(stepSize(d,x,p,cfg,bandState), Tend-t);
    if switching && ~reached && d(end)>0
        dR = span*d(end)/(p.woff-p.won);
        h = min(h,(R0min-Rout)/dR);
    end
    x = min(max(x+d*h,p.won),p.woff);
    t = min(t+h,Tend);
end
R = memR(x,p);
if fail==0 && switching && R(end)<R0min-rtol
    if search, fail = 1; else, fail = 4; end
end
r.tc = tc;  r.fail = fail;
if keepTrace
    r.t = tt;  r.Rout = RR(:,end).';
    if k < n, r.Rin = RR(:,n).'; else, r.Rin = RR(:,1).'; end  % a logic-0 operand if present
end
end

function h = stepSize(d,x,p,cfg,bandState)
span = p.woff-p.won;  floorState = 0.3*bandState*span;
h = cfg.dtMax;
for j = 1:numel(d)
    if d(j)==0, continue; end
    if d(j)<0, dist = x(j)-p.won; else, dist = p.woff-x(j); end
    h = min([h, cfg.fracAbs*span/abs(d(j)), cfg.fracRel*max(dist,floorState)/abs(d(j))]);
end
h = max(h,cfg.dtMin);
end

function dx = dxdt(V,x,p)
s = min(max((x-p.won)/(p.woff-p.won),0),1);
if V>p.von
    dx = (1-(s-1)^(2*p.pwin))*p.kon*(V/p.von-1)^p.alphaon;
elseif V<p.voff
    dx = (1-s^(2*p.pwin))*p.koff*(V/p.voff-1)^p.alphaoff;
else
    dx = 0;
end
end

function R = memR(x,p)
s = min(max((x-p.won)/(p.woff-p.won),0),1);
R = p.Ron+(p.Roff-p.Ron)*s;
end

function x = r2x(R,p)
x = p.won + (R-p.Ron)/(p.Roff-p.Ron)*(p.woff-p.won);
end

function [R0min,R1max,Hin1,Hin0] = bands(p,cfg)
if strcmp(cfg.bandRef,'endpoint')
    R0min = p.Roff*(1-cfg.logicFrac);  R1max = p.Ron*(1+cfg.logicFrac);
    Hin1  = p.Ron*(1+cfg.holdFrac);    Hin0  = p.Roff*(1-cfg.holdFrac);
else
    span = p.Roff-p.Ron;
    R0min = p.Roff-cfg.logicFrac*span; R1max = p.Ron+cfg.logicFrac*span;
    Hin1  = p.Ron+cfg.holdFrac*span;   Hin0  = p.Roff-cfg.holdFrac*span;
end
end

function R = oneStart(p,cfg)
if strcmp(cfg.operandState,'bandEdge'), [~,R] = bands(p,cfg); else, R = p.Ron; end
end

function Rs = holdStarts(p,cfg)
if strcmp(cfg.operandState,'bandEdge'), Rs = [p.Roff bands(p,cfg)]; else, Rs = p.Roff; end
end

function styleAx(ax,fn,fs)
set(ax,'FontName',fn,'FontSize',fs,'Box','on','TickDir','out','LineWidth',0.7, ...
    'XGrid','off','YGrid','off','XMinorGrid','off','YMinorGrid','off', ...
    'XMinorTick','off','YMinorTick','off');
ax.Title.FontSize = fs + 0.5;
if isprop(ax,'Toolbar'), ax.Toolbar.Visible = 'off'; end   % keep it out of the export
disableDefaultInteractivity(ax);
end

function tr = thinTrace(tr, nKeep)
% Reduce a trace to about nKeep points, log-spaced in time, always keeping
% the first and last samples. The solver stores every Euler step (up to
% ~2e4 per curve), which makes the vector PDF heavy and slow to export;
% at this resolution the plotted curves are visually identical.
n = numel(tr.t);
if n <= nKeep, return; end
tp = max(tr.t, 1e-15);
tg = logspace(log10(tp(2)), log10(tp(end)), nKeep-1);
% min(..., n) guards the last target, which round-off can push past tp(end)
idx = unique([1, arrayfun(@(g) min([find(tp >= g, 1), n]), tg), n]);
tr.t = tr.t(idx);  tr.Rout = tr.Rout(idx);  tr.Rin = tr.Rin(idx);
end