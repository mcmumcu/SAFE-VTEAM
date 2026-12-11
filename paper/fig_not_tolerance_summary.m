function result = fig_not_tolerance_summary(mode, scope, varargin)
% MAGIC NOT: paired-family analysis with endpoint-validated common pulses.
% Usage:
%   result = fig_not_tolerance_summary; % comparison band, full sweep
%   result = fig_not_tolerance_summary('diagnostic','point');
%   result = fig_not_tolerance_summary('comparison','full');
%   result = fig_not_tolerance_summary('diagnostic','full');
% Optional name-value pairs (defaults first):
%   'bandRef'      'endpoint' | 'span'
%   'operandState' 'bandEdge' | 'ideal'
%   'V0', 'checkConvergence', 'saveFigs', 'outDir'
% comparison: output 0.1%, retention 1%; diagnostic: output/retention 1%.
% Bands are fractions of the target endpoint, as in
% magic_logic_corner_analysis.m:
%   logic 1 written : R <= Ron *(1+logicFrac)   stored : R <= Ron *(1+holdFrac)
%   logic 0 written : R >= Roff*(1-logicFrac)   stored : R >= Roff*(1-holdFrac)
% and operands start at the least favourable point of the write band
% ('bandEdge'): a logic-1 operand at Ron*(1+logicFrac); a logic-0 operand
% at Roff in the switching pattern and, in the hold pattern, at BOTH Roff
% and Roff*(1-logicFrac). 'span' + 'ideal' uses bands as fractions of
% Roff-Ron and operands at Ron/Roff.
% This is a GLOBAL paired-family study, not the 257-point joint study.
% Tstar is computed separately per family and voltage. At the reference
% voltage the union of the four families is also replayed at one pulse.
% State integration: adaptive explicit Euler; energy: left-endpoint power.
% Event steps are shortened to the write boundary, including at Tmax.
% Only floating-point roundoff (64 eps at Roff) is allowed in predicates.
% All states are checked after every step, including the final step.
% Fixed states use exact constant-power integration for the remaining time.
% Failure codes: 0 valid; 1 timeout; 2 input retention; 3 output hold;
% 4 switching output invalid at issued pulse end. First detected failure
% is reported; this is not an exhaustive list of simultaneous violations.
% Outputs: MAT with configuration and arrays, and a text log; full mode
% also produces the original 2x4 PDF/PNG layout. Stored Tw/Tn are ps,
% stored energies are fJ; simulation internals use SI units.

if nargin < 1, mode = 'comparison'; end
if nargin < 2, scope = 'full'; end
mode = validatestring(mode, {'diagnostic','comparison'});
scope = validatestring(scope, {'point','full'});
cfg.mode = mode; cfg.scope = scope;
cfg.bandRef = 'endpoint';
cfg.operandState = 'bandEdge';
cfg.cornerMode = 'grid';
cfg.Tmax = 10e-9;
cfg.logicFrac = 1e-3;
if strcmp(mode,'diagnostic'), cfg.logicFrac = 1e-2; end
cfg.holdFrac = 1e-2;
cfg.fracAbs = 5e-3; cfg.fracRel = 2e-2;
cfg.dtMax = 0.5e-12; cfg.dtMin = 1e-17;
cfg.Rsw = 2; % two lumped series switches, 4 ohms total
cfg.referenceV = 1.28;
cfg.V0 = cfg.referenceV;
if strcmp(scope,'full'), cfg.V0 = 0.70:0.01:1.95; end
cfg.checkConvergence = true; % reference point only, dt and state caps halved
cfg.saveFigs = true;
cfg.outDir = '';
cfg = apply_options(cfg, varargin);
cfg.bandRef = validatestring(cfg.bandRef, {'endpoint','span'});
cfg.operandState = validatestring(cfg.operandState, {'bandEdge','ideal'});
if isempty(cfg.outDir)
    root = 'paper_figs_not';
    if strcmp(cfg.bandRef,'span') && strcmp(cfg.operandState,'ideal')
        root = 'paper_figs_not_checked';
    end
    cfg.outDir = fullfile(root,mode,scope);
end
if ~exist(cfg.outDir,'dir'), mkdir(cfg.outDir); end

p.Ron=1e3; p.Roff=300e3; p.von=1.5; p.voff=-0.3;
p.alphaon=4; p.alphaoff=4; p.kon=-216.2; p.koff=0.091;
p.won=0; p.woff=3e-9; p.pwin=10;
fam(1)=mkfam('ron_roff','Ron','Roff','$R_{\mathrm{ON}}$--$R_{\mathrm{OFF}}$');
fam(2)=mkfam('von_voff','von','voff','$V_{\mathrm{ON}}$--$V_{\mathrm{OFF}}$');
fam(3)=mkfam('kon_koff','kon','koff','$k_{\mathrm{ON}}$--$k_{\mathrm{OFF}}$');
fam(4)=mkfam('alphaon_alphaoff','alphaon','alphaoff', ...
    '$\alpha_{\mathrm{ON}}$--$\alpha_{\mathrm{OFF}}$');
fid=fopen(fullfile(cfg.outDir,'summary.txt'),'w');
assert(fid >= 0,'Cannot open summary.txt');
cleanup=onCleanup(@() fclose(fid)); %#ok<NASGU>
t0=tic;
res=run_sweep(p,cfg,fam);
print_summary(res,cfg,fid);
refCfg=cfg; refCfg.V0=cfg.referenceV;
[~,iref]=min(abs(cfg.V0-cfg.referenceV));
assert(abs(cfg.V0(iref)-cfg.referenceV)<1e-10);
reference=res;
for j=1:numel(res)
    fields={'Tw','Tn','E1w','E0w','Ew','E1n','fail','Tcandidate'};
    for k=1:numel(fields)
        reference(j).(fields{k})=res(j).(fields{k})(iref);
    end
end
% Revalidate ALL paired-family cases at a common reference pulse.
cs={};
for j=1:numel(fam), cs=[cs build_corners(p,fam(j),cfg)]; end %#ok<AGROW>
common=evaluate_point(cs,p,cfg,cfg.referenceV);
logline(fid,'\nFamily-union replay at %.3f V: code=%d, T=%.9f ns\n', ...
    cfg.referenceV,common.fail,common.Tcandidate*1e9);
if common.fail==0
    logline(fid,'Shared-pulse energies: IN1=%.6f, IN0=%.6f fJ\n', ...
        common.E1w*1e15,common.E0w*1e15);
end
convergence=[];
if cfg.checkConvergence
    fine=refCfg;
    fine.dtMax=cfg.dtMax/2; fine.fracAbs=cfg.fracAbs/2;
    fine.fracRel=cfg.fracRel/2; fine.dtMin=cfg.dtMin/2;
    finer=run_sweep(p,fine,fam);
    convergence=struct('cfg',fine,'res',finer);
    logline(fid,'\nReference-point refinement (not an automatic convergence proof):\n');
    logline(fid,'family                 base_ps       fine_ps      change_pct  codes\n');
    for j=1:numel(res)
        a=reference(j).Tw; b=finer(j).Tw;
        logline(fid,'%-22s %12.6f %12.6f %12.6g   %d/%d\n', ...
            fam(j).name,a,b,100*(b-a)/b,reference(j).fail,finer(j).fail);
    end
end
result=struct('res',res,'p',p,'cfg',cfg,'fam',fam, ...
    'reference',reference,'common',common,'convergence',convergence);
save(fullfile(cfg.outDir,'fig_not_tolerance_data.mat'), ...
    'result','res','p','cfg','fam','reference','common','convergence');
if strcmp(scope,'full')
    f=draw_panel(res,fam,cfg);
    if cfg.saveFigs
        base=fullfile(cfg.outDir,'fig_not_tolerance');
        exportgraphics(f,[base '.pdf'],'ContentType','vector','BackgroundColor','white');
        exportgraphics(f,[base '.png'],'Resolution',600,'BackgroundColor','white');
    end
end
logline(fid,'\nElapsed %.1f s. Results: %s\n',toc(t0),cfg.outDir);
end

function out=run_sweep(p,cfg,fam)
out=struct([]);
for j=1:numel(fam)
    cs=build_corners(p,fam(j),cfg);
    out(j).name=fam(j).name; out(j).nCorner=numel(cs);
    names={'Tw','Tn','E1w','E0w','Ew','E1n','Tcandidate'};
    for k=1:numel(names), out(j).(names{k})=nan(size(cfg.V0)); end
    out(j).fail=zeros(size(cfg.V0));
    for i=1:numel(cfg.V0)
        r=evaluate_point(cs,p,cfg,cfg.V0(i));
        for k=1:numel(names)
            field=names{k}; scale=1e15;
            if startsWith(field,'T'), scale=1e12; end
            out(j).(field)(i)=r.(field)*scale;
        end
        out(j).fail(i)=r.fail;
    end
    good=out(j).fail==0;
    out(j).vlo=NaN; out(j).vhi=NaN;
    if any(good)
        out(j).vlo=min(cfg.V0(good)); out(j).vhi=max(cfg.V0(good));
    end
end
end

function z=evaluate_point(cs,p,cfg,V)
z=struct('Tw',NaN,'Tn',NaN,'E1w',NaN,'E0w',NaN, ...
    'Ew',NaN,'E1n',NaN,'Tcandidate',NaN,'fail',0);
% Nominal reference uses its OWN pulse and is verified for BOTH patterns.
rn=sim_not(p,cfg,V,1,[]);
if rn.ok
    n1=sim_not(p,cfg,V,1,rn.tc); n0ok=true;
    for R0s=hold_starts(p,cfg)
        n0=sim_not(p,cfg,V,0,rn.tc,R0s); n0ok=n0ok && n0.ok;
    end
    if n1.ok && n0ok, z.Tn=rn.tc; z.E1n=n1.E; end
end
times=zeros(1,numel(cs));
for c=1:numel(cs)
    r=sim_not(cs{c},cfg,V,1,[]);
    if ~r.ok, z.fail=r.fail; return; end
    times(c)=r.tc;
end
T=max(times); z.Tcandidate=T;
e1=-Inf; e0=-Inf;
for c=1:numel(cs)
    r1=sim_not(cs{c},cfg,V,1,T);
    if ~r1.ok, z.fail=r1.fail; return; end
    e1=max(e1,r1.E);
    for R0s=hold_starts(cs{c},cfg)
        r0=sim_not(cs{c},cfg,V,0,T,R0s);
        if ~r0.ok, z.fail=r0.fail; return; end
        e0=max(e0,r0.E);
    end
end
z.Tw=T; z.E1w=e1; z.E0w=e0; z.Ew=max(e1,e0);
end

function r=sim_not(p,cfg,V,inp,Tstop,R0start)
% R0start: start resistance of a logic-0 operand (hold pattern only).
if nargin<6 || isempty(R0start), R0start=p.Roff; end
span=p.Roff-p.Ron;
[R0min,R1max,Hin1,Hin0]=bands(p,cfg);
bandState=(p.Roff-R0min)/span; % output write band, fraction of the span
rtol=64*eps(p.Roff); % floating-point rounding only, in ohms
search=isempty(Tstop);
Tend=cfg.Tmax; if ~search, Tend=Tstop; end
if inp==1, xin=r2x(one_start(p,cfg),p); else, xin=r2x(R0start,p); end
x=[xin p.won];
t=0; E=0; tc=NaN; fail=0;
while true
    R=memR(x,p);
    if (inp==1 && R(1)>Hin1+rtol) || (inp==0 && R(1)<Hin0-rtol)
        fail=2; break;
    end
    if inp==0 && R(2)>R1max+rtol, fail=3; break; end
    reached=inp==1 && R(2)>=R0min-rtol;
    if reached && isnan(tc), tc=t; end
    if search && reached, break; end
    if t>=Tend, break; end
    I=V/(sum(R)+2*cfg.Rsw);
    d=[dxdt(I*R(1),x(1),p) dxdt(-I*R(2),x(2),p)];
    power=I^2*sum(R);
    if all(d==0)
        E=E+power*(Tend-t); t=Tend; continue;
    end
    h=min(step_size(d,x,p,cfg,bandState),Tend-t);
    % Land on the switching boundary within the current Euler segment.
    % The same event split is used in timing and fixed-pulse replays.
    if inp==1 && ~reached && d(2)>0
        dR=span*d(2)/(p.woff-p.won);
        h=min(h,(R0min-R(2))/dR);
    end
    if ~(isfinite(h) && h>0 && t+h>t)
        error('Integration step stalled at V=%.6g, t=%.9g s.',V,t);
    end
    E=E+power*h;
    x=min(max(x+d*h,p.won),p.woff);
    t=min(t+h,Tend);
end
% The loop checks the updated state BEFORE testing t>=Tend.
R=memR(x,p);
if fail==0 && inp==1 && R(2)<R0min-rtol
    if search, fail=1; else, fail=4; end
end
if inp==0, tc=0; end
r=struct('tc',tc,'E',E,'ok',fail==0,'fail',fail, ...
    'RinEnd',R(1),'RoutEnd',R(2),'tEnd',t);
end

function h=step_size(d,x,p,cfg,bandState)
% bandState: output write band as a fraction of the Roff-Ron span
% (= logicFrac for span-referenced bands).
span=p.woff-p.won; floorState=0.3*bandState*span;
h=cfg.dtMax;
for j=1:2
    if d(j)==0, continue; end
    if d(j)<0, dist=x(j)-p.won; else, dist=p.woff-x(j); end
    h=min([h,cfg.fracAbs*span/abs(d(j)), ...
        cfg.fracRel*max(dist,floorState)/abs(d(j))]);
end
h=max(h,cfg.dtMin);
end

function dx=dxdt(V,x,p)
s=min(max((x-p.won)/(p.woff-p.won),0),1);
if V>p.von
    dx=(1-(s-1)^(2*p.pwin))*p.kon*(V/p.von-1)^p.alphaon;
elseif V<p.voff
    dx=(1-s^(2*p.pwin))*p.koff*(V/p.voff-1)^p.alphaoff;
else
    dx=0;
end
end

function R=memR(x,p)
s=min(max((x-p.won)/(p.woff-p.won),0),1);
R=p.Ron+(p.Roff-p.Ron)*s;
end

function x=r2x(R,p)
x=p.won+(R-p.Ron)/(p.Roff-p.Ron)*(p.woff-p.won);
end

function [R0min,R1max,Hin1,Hin0]=bands(p,cfg)
% Write (logicFrac) and retention (holdFrac) bands of one corner.
if strcmp(cfg.bandRef,'endpoint')
    R0min=p.Roff*(1-cfg.logicFrac); R1max=p.Ron*(1+cfg.logicFrac);
    Hin1=p.Ron*(1+cfg.holdFrac);    Hin0=p.Roff*(1-cfg.holdFrac);
else
    span=p.Roff-p.Ron;
    R0min=p.Roff-cfg.logicFrac*span; R1max=p.Ron+cfg.logicFrac*span;
    Hin1=p.Ron+cfg.holdFrac*span;    Hin0=p.Roff-cfg.holdFrac*span;
end
end

function R=one_start(p,cfg)
% Start resistance of a logic-1 operand.
if strcmp(cfg.operandState,'bandEdge')
    [~,R]=bands(p,cfg);
else
    R=p.Ron;
end
end

function Rs=hold_starts(p,cfg)
% Start resistances of a logic-0 operand in the hold pattern.
if strcmp(cfg.operandState,'bandEdge')
    R0min=bands(p,cfg); Rs=[p.Roff R0min];
else
    Rs=p.Roff;
end
end

function cfg=apply_options(cfg,args)
assert(mod(numel(args),2)==0,'Options must be name-value pairs.');
for i=1:2:numel(args)
    name=args{i};
    assert(isfield(cfg,name) || strcmp(name,'outDir'),'Unknown option %s.',name);
    cfg.(name)=args{i+1};
end
end

function f=mkfam(name,a,b,label)
f=struct('name',name,'fA',a,'fB',b,'label',label, ...
    'multA',[.85 1 1.15],'multB',[.70 1 1.30]);
end

function cs=build_corners(p,f,cfg)
cs={};
assert(any(strcmp(cfg.cornerMode,{'grid','oat'})),'Invalid cornerMode');
for a=f.multA
    for b=f.multB
        if strcmp(cfg.cornerMode,'oat') && a~=1 && b~=1, continue; end
        q=p; q.(f.fA)=p.(f.fA)*a; q.(f.fB)=p.(f.fB)*b;
        cs{end+1}=q; %#ok<AGROW>
    end
end
end

function print_summary(res,cfg,fid)
logline(fid,'NOT: %s, %s; output %.3g%%, input %.3g%%; dtMax %.3g ps\n', ...
    cfg.mode,cfg.scope,100*cfg.logicFrac,100*cfg.holdFrac,cfg.dtMax*1e12);
logline(fid,'Bands referenced to: %s; operand start: %s\n',cfg.bandRef,cfg.operandState);
logline(fid,'Failure codes: 0 valid, 1 timeout, 2 input, 3 hold output, 4 switch output\n');
[~,i]=min(abs(cfg.V0-cfg.referenceV));
logline(fid,'\nREFERENCE %.3f V (energies use each family pulse):\n',cfg.V0(i));
logline(fid,'family                 Tstar_ns      Tnom_ns       E1_fJ       E0_fJ code\n');
for j=1:numel(res)
    r=res(j);
    logline(fid,'%-22s %12.8f %12.8f %11.5f %11.5f %d\n', ...
        r.name,r.Tw(i)/1000,r.Tn(i)/1000,r.E1w(i),r.E0w(i),r.fail(i));
    if strcmp(cfg.scope,'full')
        mask=r.fail==0;
        edges=diff([false mask false]); a=find(edges==1); b=find(edges==-1)-1;
        logline(fid,'  Valid sampled runs:');
        for k=1:numel(a), logline(fid,' [%.2f, %.2f]',cfg.V0(a(k)),cfg.V0(b(k))); end
        logline(fid,' V; failures [1..4]=%d %d %d %d\n', ...
            sum(r.fail==1),sum(r.fail==2),sum(r.fail==3),sum(r.fail==4));
    end
end
logline(fid,'No joint/family ratio is inferred without a matching joint run.\n');
end

function logline(fid,varargin)
fprintf(varargin{:}); fprintf(fid,varargin{:});
end

function fig = draw_panel(res, fam, cfg)
V0 = cfg.V0;
fig = figure('Color','w','Units','centimeters', ...
             'Position',[1 1 17.8 10.4],'PaperPositionMode','auto', ...
             'Renderer','painters');
tl = tiledlayout(fig,2,4,'TileSpacing','compact','Padding','compact');

col  = [0.102 0.420 0.353];      % IN = 1
col0 = [0.498 0.749 0.682];      % IN = 0
gTO  = [0.885 0.885 0.885];
gDI  = [0.955 0.955 0.955];

ylT = common_lims([[res.Tw] [res.Tn]]);
ylE = common_lims([[res.E1w] [res.E0w] [res.E1n]]);
letters = 'abcdefgh';
hL = gobjects(1,3);

for j = 1:numel(res)
    for row = 1:2
        ax = nexttile(tl, (row-1)*4 + j); hold(ax,'on');
        if row == 1, yl = ylT; else, yl = ylE; end

        % --- failure-mechanism shading -----------------------------------
        for b = contiguous(res(j).fail == 1, V0)
            patch(ax,[b(1) b(2) b(2) b(1)],[yl(1) yl(1) yl(2) yl(2)], ...
                  gTO,'EdgeColor','none');
        end
        for b = contiguous(res(j).fail >= 2, V0)
            patch(ax,[b(1) b(2) b(2) b(1)],[yl(1) yl(1) yl(2) yl(2)], ...
                  gDI,'EdgeColor','none');
            draw_hatch(ax, b(1), b(2), [V0(1) V0(end)], yl, 0.085, [0.72 0.72 0.72]);
        end
        for v = [res(j).vlo res(j).vhi]
            if isfinite(v)
                plot(ax,[v v],yl,'--','Color',[0.40 0.40 0.40],'LineWidth',0.7);
            end
        end

        % --- curves -------------------------------------------------------
        if row == 1
            h1 = plot(ax,V0,res(j).Tw ,'-' ,'Color',col ,'LineWidth',1.6);
            h3 = plot(ax,V0,res(j).Tn ,'--','Color',[0.30 0.30 0.30],'LineWidth',0.95);
            title(ax, fam(j).label,'Interpreter','latex', ...
                  'FontWeight','normal','FontSize',9);
            if j == 1, ylabel(ax,'Worst-case time (ps)'); end
            edge_labels(ax, res(j), yl);
        else
            h1 = plot(ax,V0,res(j).E1w,'-' ,'Color',col ,'LineWidth',1.6);
            h2 = plot(ax,V0,res(j).E0w,'--','Color',col0,'LineWidth',1.4);
            h3 = plot(ax,V0,res(j).E1n,'--','Color',[0.30 0.30 0.30],'LineWidth',0.95);
            xlabel(ax,'$V_0$ (V)','Interpreter','latex');
            if j == 1, ylabel(ax,'Worst-case energy (fJ)'); end
            if j == 1, hL = [h1 h2 h3]; end
        end

        set(ax,'YScale','log','Layer','top','Box','on');
        xlim(ax,[V0(1) V0(end)]); ylim(ax,yl);
        grid(ax,'on'); ax.GridAlpha = 0.28;
        ax.YMinorGrid = 'on'; ax.MinorGridAlpha = 0.11; ax.XMinorGrid = 'off';
        ax.FontName = 'Times'; ax.FontSize = 8.1;
        ax.LineWidth = 0.75; ax.TickDir = 'out';
        if j > 1, ax.YTickLabel = []; end
        if row == 1, ax.XTickLabel = []; end
        text(ax,0.035,0.945,sprintf('(%s)',letters((row-1)*4+j)), ...
             'Units','normalized','HorizontalAlignment','left', ...
             'VerticalAlignment','top','FontWeight','bold','FontSize',8.2, ...
             'FontName','Times');
    end
end

hTO = patch(NaN,NaN,gTO,'EdgeColor','none');
hDI = patch(NaN,NaN,gDI,'EdgeColor',[0.72 0.72 0.72]);
lgd = legend([hL hTO hDI], ...
       {'worst case, IN = 1 (switching)','worst case, IN = 0 (hold)', ...
        'nominal switching, own pulse','switch timeout','state validity failure'}, ...
       'Orientation','horizontal','NumColumns',3,'Box','off', ...
       'FontSize',7.8,'FontName','Times');
lgd.Layout.Tile = 'south';
end

function edge_labels(ax, r, yl)
if isfinite(r.vlo)
    text(ax, r.vlo, yl(1), sprintf('  %.2f V', r.vlo), 'FontSize',6.6, ...
         'Color',[0.28 0.28 0.28],'VerticalAlignment','bottom', ...
         'HorizontalAlignment','left','FontName','Times');
end
if isfinite(r.vhi)
    text(ax, r.vhi, yl(2), sprintf('%.2f V  ', r.vhi), 'FontSize',6.6, ...
         'Color',[0.28 0.28 0.28],'VerticalAlignment','top', ...
         'HorizontalAlignment','right','FontName','Times');
end
end

function b = contiguous(mask, x)
% contiguous runs of true, returned as 2xN voltage spans (midpoint edges)
b = zeros(2,0); i = 1; n = numel(mask);
while i <= n
    if mask(i)
        j = i; while j < n && mask(j+1), j = j+1; end
        if i == 1, a = x(1); else, a = 0.5*(x(i-1)+x(i)); end
        if j == n, c = x(n); else, c = 0.5*(x(j)+x(j+1)); end
        b(:,end+1) = [a; c]; %#ok<AGROW>
        i = j + 1;
    else
        i = i + 1;
    end
end
end

function draw_hatch(ax, xa, xb, xl, yl, spacing, col)
% 45-degree hatch drawn in visual coordinates so it stays straight on a
% log y axis. u,v are normalised axes coordinates.
ly1 = log10(yl(1)); ly2 = log10(yl(2));
ua  = (xa-xl(1))/(xl(2)-xl(1));  ub = (xb-xl(1))/(xl(2)-xl(1));
for c = -1 : spacing : 1
    u1 = max(ua, -c);  u2 = min(ub, 1-c);
    if u2 <= u1, continue; end
    uu = [u1 u2];  vv = uu + c;
    xx = xl(1) + uu*(xl(2)-xl(1));
    yy = 10.^(ly1 + vv*(ly2-ly1));
    plot(ax, xx, yy, '-', 'Color', col, 'LineWidth', 0.4);
end
end

function lims = common_lims(v)
v = v(isfinite(v) & v > 0);
if isempty(v), lims = [1 10]; return; end
pad = 1.6;
if max(v)/min(v) > 30
    lims = [10^floor(log10(min(v)/pad)), 10^ceil(log10(max(v)*pad))];
else
    lims = [min(v)/pad, max(v)*pad];
end
if lims(1) >= lims(2), lims = lims .* [0.5 2]; end
end

