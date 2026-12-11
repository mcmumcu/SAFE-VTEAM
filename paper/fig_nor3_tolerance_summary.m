function result = fig_nor3_tolerance_summary(mode, scope, varargin)
% MAGIC NOR3: paired-family analysis with endpoint-validated common pulses.
% Usage:
%   result = fig_nor3_tolerance_summary; % comparison band, full sweep
%   result = fig_nor3_tolerance_summary('diagnostic','point');
%   result = fig_nor3_tolerance_summary('comparison','full');
%   result = fig_nor3_tolerance_summary('diagnostic','full');
% comparison: output 0.1%, retention 1%; diagnostic: output/retention 1%.
% Bands are fractions of the target endpoint, as in
% magic_logic_corner_analysis.m:
%   logic 1 written : R <= Ron *(1+logicFrac)   stored : R <= Ron *(1+holdFrac)
%   logic 0 written : R >= Roff*(1-logicFrac)   stored : R >= Roff*(1-holdFrac)
% and operands start at the least favourable point of the write band
% ('bandEdge'): logic-1 operands at Ron*(1+logicFrac); logic-0 operands at
% Roff in the switching patterns and, in the all-zero hold pattern, at BOTH
% Roff and Roff*(1-logicFrac). 'span' + 'ideal' uses bands as fractions
% of Roff-Ron and operands at Ron/Roff.
% Optional name-value pairs (defaults first):
%   'bandRef'      'endpoint' | 'span'
%   'operandState' 'bandEdge' | 'ideal'
%   'V0', 'checkConvergence', 'saveFigs', 'outDir'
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
% also produces the original 2x4 PDF/PNG layout. Stored Tw/Tn/Tk are ps,
% stored energies are fJ; simulation internals and result.common use SI.
% Tk rows: k=1,2,3. Ek rows: k=0,1,2,3.
% Classes: 000; 001/010/100; 011/101/110; 111.
% Multiplicities are 1,3,3,1; the solver checks all three input states.
% No multiplicity factor is needed for worst-pattern maxima.
% Figure hatching groups state failures; MAT/text retain codes 2/3/4.

if nargin < 1, mode = 'comparison'; end
if nargin < 2, scope = 'full'; end % tek bir nokta için diagnostic
mode = validatestring(mode, {'diagnostic','comparison'});
scope = validatestring(scope, {'point','full'});
cfg.mode = mode; cfg.scope = scope;
cfg.bandRef = 'endpoint';
cfg.operandState = 'bandEdge';
cfg.cornerMode = 'grid';
cfg.fanIn = 3; % global identical devices: k=0,1,2,3 logic-1 inputs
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
    root = 'paper_figs_nor3';
    if strcmp(cfg.bandRef,'span') && strcmp(cfg.operandState,'ideal')
        root = 'paper_figs_nor3_checked';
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
    fields={'Tw','Tn','Ew','En','fail','Tcandidate','Tk','Ek'};
    for k=1:numel(fields)
        values=res(j).(fields{k});
        reference(j).(fields{k})=values(:,iref);
    end
end
% Revalidate ALL paired-family cases at a common reference pulse.
cs={};
for j=1:numel(fam), cs=[cs build_corners(p,fam(j),cfg)]; end %#ok<AGROW>
common=evaluate_point(cs,p,cfg,cfg.referenceV);
logline(fid,'\nFamily-union replay at %.3f V: code=%d, T=%.9f ns\n', ...
    cfg.referenceV,common.fail,common.Tcandidate*1e9);
if common.fail==0
    logline(fid,'Shared-pulse energies [fJ]: 000=%.6f, k1=%.6f, k2=%.6f, 111=%.6f\n', ...
        common.Ek(1)*1e15,common.Ek(2)*1e15, ...
        common.Ek(3)*1e15,common.Ek(4)*1e15);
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
save(fullfile(cfg.outDir,'fig_nor3_tolerance_data.mat'), ...
    'result','res','p','cfg','fam','reference','common','convergence');
if strcmp(scope,'full')
    f=draw_panel(res,fam,cfg);
    if cfg.saveFigs
        base=fullfile(cfg.outDir,'fig_nor3_tolerance');
        exportgraphics(f,[base '.pdf'],'ContentType','vector','BackgroundColor','white');
        exportgraphics(f,[base '.png'],'Resolution',600,'BackgroundColor','white');
    end
end
logline(fid,'\nElapsed %.1f s. Results: %s\n',toc(t0),cfg.outDir);
end

function out=run_sweep(p,cfg,fam)
out=struct([]); n=cfg.fanIn;
for j=1:numel(fam)
    cs=build_corners(p,fam(j),cfg);
    out(j).name=fam(j).name; out(j).nCorner=numel(cs);
    names={'Tw','Tn','Ew','En','Tcandidate'};
    for q=1:numel(names), out(j).(names{q})=nan(size(cfg.V0)); end
    out(j).Tk=nan(n,numel(cfg.V0));
    out(j).Ek=nan(n+1,numel(cfg.V0));
    out(j).fail=zeros(size(cfg.V0));
    for i=1:numel(cfg.V0)
        r=evaluate_point(cs,p,cfg,cfg.V0(i));
        for q=1:numel(names)
            field=names{q}; scale=1e15;
            if startsWith(field,'T'), scale=1e12; end
            out(j).(field)(i)=r.(field)*scale;
        end
        out(j).Tk(:,i)=r.Tk*1e12;
        out(j).Ek(:,i)=r.Ek*1e15;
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
n=cfg.fanIn;
z=struct('Tw',NaN,'Tn',NaN,'Tk',nan(n,1),'Ek',nan(n+1,1), ...
    'Ew',NaN,'En',NaN,'Tcandidate',NaN,'fail',0);
% Nominal reference uses its own common pulse, validated for all patterns.
nt=zeros(n,1); nominalOK=true;
for k=1:n
    rn=sim_nor(p,cfg,V,k,[]);
    if ~rn.ok, nominalOK=false; break; end
    nt(k)=rn.tc;
end
if nominalOK
    tn=max(nt); en=-Inf;
    for k=0:n
        for R0s=pattern_starts(p,cfg,k)
            rn=sim_nor(p,cfg,V,k,tn,R0s);
            if ~rn.ok, nominalOK=false; break; end
            en=max(en,rn.E);
        end
        if ~nominalOK, break; end
    end
    if nominalOK, z.Tn=tn; z.En=en; end
end
times=zeros(n,numel(cs));
for c=1:numel(cs)
    for k=1:n
        r=sim_nor(cs{c},cfg,V,k,[]);
        if ~r.ok, z.fail=r.fail; return; end
        times(k,c)=r.tc;
    end
end
T=max(times(:)); z.Tcandidate=T;
ek=-Inf(n+1,1);
for c=1:numel(cs)
    for k=0:n
        for R0s=pattern_starts(cs{c},cfg,k)
            r=sim_nor(cs{c},cfg,V,k,T,R0s);
            if ~r.ok, z.fail=r.fail; return; end
            ek(k+1)=max(ek(k+1),r.E);
        end
    end
end
z.Tw=T; z.Tk=max(times,[],2); z.Ek=ek; z.Ew=max(ek);
end

function r=sim_nor(p,cfg,V,k,Tstop,R0start)
% R0start: start resistance of the logic-0 operands (default Roff).
if nargin<6 || isempty(R0start), R0start=p.Roff; end
% k is the number of logic-1 inputs; all inputs evolve independently.
% Input devices have identical parameters in a global corner, therefore
% permutations with the same k are electrically equivalent.
n=cfg.fanIn; switching=k>0;
span=p.Roff-p.Ron;
[R0min,R1max,Hin1,Hin0]=bands(p,cfg);
bandState=(p.Roff-R0min)/span; % output write band, fraction of the span
rtol=64*eps(p.Roff); % floating-point rounding only, in ohms
search=isempty(Tstop);
Tend=cfg.Tmax; if ~search, Tend=Tstop; end
levels=[true(1,k) false(1,n-k)];
x=[r2x(R0start,p)*ones(1,n) p.won]; x(levels)=r2x(one_start(p,cfg),p);
t=0; E=0; tc=NaN; fail=0;
while true
    R=memR(x,p); Rin=R(1:n); Rout=R(end);
    if any(Rin(levels)>Hin1+rtol) || any(Rin(~levels)<Hin0-rtol)
        fail=2; break;
    end
    if ~switching && Rout>R1max+rtol, fail=3; break; end
    reached=switching && Rout>=R0min-rtol;
    if reached && isnan(tc), tc=t; end
    if search && reached, break; end
    if t>=Tend, break; end
    Rpar=1/sum(1./Rin);
    I=V/(Rpar+Rout+2*cfg.Rsw);
    vin=I*Rpar; vout=-I*Rout;
    d=zeros(1,n+1);
    for j=1:n, d(j)=dxdt(vin,x(j),p); end
    d(end)=dxdt(vout,x(end),p);
    % Sum of all input-device powers and the output power. No switch loss.
    power=vin^2*sum(1./Rin)+vout^2/Rout;
    if all(d==0)
        E=E+power*(Tend-t); t=Tend; continue;
    end
    h=min(step_size(d,x,p,cfg,bandState),Tend-t);
    % Apply the same event split in timing and fixed-pulse replays.
    if switching && ~reached && d(end)>0
        dR=span*d(end)/(p.woff-p.won);
        h=min(h,(R0min-Rout)/dR);
    end
    if ~(isfinite(h) && h>0 && t+h>t)
        error('Integration step stalled at V=%.6g, t=%.9g s.',V,t);
    end
    E=E+power*h;
    x=min(max(x+d*h,p.won),p.woff);
    t=min(t+h,Tend);
end
% Updated input and hold states have been checked even when t==Tend.
R=memR(x,p);
if fail==0 && switching && R(end)<R0min-rtol
    if search, fail=1; else, fail=4; end
end
if ~switching, tc=0; end
r=struct('tc',tc,'E',E,'ok',fail==0,'fail',fail, ...
    'RinEnd',R(1:n),'RoutEnd',R(end),'tEnd',t);
end

function h=step_size(d,x,p,cfg,bandState)
% bandState: output write band as a fraction of the Roff-Ron span
% (= logicFrac for span-referenced bands).
span=p.woff-p.won; floorState=0.3*bandState*span;
h=cfg.dtMax;
for j=1:numel(d)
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
logline(fid,'NOR3: %s, %s; output %.3g%%, input %.3g%%; dtMax %.3g ps\n', ...
    cfg.mode,cfg.scope,100*cfg.logicFrac,100*cfg.holdFrac,cfg.dtMax*1e12);
logline(fid,'Bands referenced to: %s; operand start: %s\n',cfg.bandRef,cfg.operandState);
logline(fid,'Pattern classes: k1=001/010/100; k2=011/101/110.\n');
logline(fid,'Failure codes: 0 valid, 1 timeout, 2 input, 3 hold output, 4 switch output\n');
[~,i]=min(abs(cfg.V0-cfg.referenceV));
logline(fid,'\nREFERENCE %.3f V (energies use each family pulse):\n',cfg.V0(i));
logline(fid,'family                 Tstar_ns      Tnom_ns       E000_fJ       Ek1_fJ       Ek2_fJ      E111_fJ code\n');
for j=1:numel(res)
    r=res(j);
    logline(fid,'%-22s %12.8f %12.8f %11.5f %11.5f %11.5f %11.5f %d\n', ...
        r.name,r.Tw(i)/1000,r.Tn(i)/1000, ...
        r.Ek(1,i),r.Ek(2,i),r.Ek(3,i),r.Ek(4,i),r.fail(i));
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

function [ord, labs, cols] = pattern_style(n)
% Plot order: switching classes k=1..n, followed by hold class k=0.
ord  = [1:n 0];
base = [0.071 0.329 0.235; 0.247 0.576 0.467; 0.576 0.788 0.714;
        0.729 0.867 0.812];
cols = base(1:numel(ord), :);
labs = cell(1,numel(ord));
for i = 1:numel(ord)
    k = ord(i);
    s = [repmat('1',1,k) repmat('0',1,n-k)];
    m = nchoosek(n,k);
    if m > 1, labs{i} = sprintf('%s (\\times%d)', s, m);
    else,     labs{i} = s; end
end
% Governing timing/energy class is determined numerically, not assumed.
end

%% ========================================================================
%  FIGURE
%% ========================================================================
function fig = draw_panel(res, fam, cfg)
V0 = cfg.V0;  n = cfg.fanIn;
[ord, labs, cols] = pattern_style(n);
styles = {'-', '--', ':', '-.'};
widths = [1.7 1.4 1.5 1.3];
gTO = [0.885 0.885 0.885];
gDI = [0.955 0.955 0.955];

fig = figure('Color','w','Units','centimeters', ...
             'Position',[1 1 17.8 10.6],'PaperPositionMode','auto', ...
             'Renderer','painters');
tl = tiledlayout(fig,2,4,'TileSpacing','compact','Padding','compact');

ylT = common_lims([reshape([res.Tk],1,[]), reshape([res.Tn],1,[])]);
ylE = common_lims([reshape([res.Ek],1,[]), reshape([res.En],1,[])]);
letters = 'abcdefgh';
hP = gobjects(1,numel(ord));  hN = gobjects(1);

for j = 1:numel(res)
    for row = 1:2
        ax = nexttile(tl, (row-1)*4 + j); hold(ax,'on');
        if row == 1, yl = ylT; else, yl = ylE; end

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

        % patterns are drawn back to front so the governing one sits on top
        for i = numel(ord):-1:1
            k = ord(i);
            if row == 1
                if k == 0, continue; end          % no switching time
                y = res(j).Tk(k,:);
            else
                y = res(j).Ek(k+1,:);
            end
            hh = plot(ax, V0, y, styles{min(i,4)}, 'Color', cols(i,:), ...
                      'LineWidth', widths(min(i,4)));
            if j == 1 && row == 2, hP(i) = hh; end
        end
        if row == 1
            hn = plot(ax,V0,res(j).Tn,'--','Color',[0.30 0.30 0.30],'LineWidth',0.95);
            title(ax, fam(j).label,'Interpreter','latex', ...
                  'FontWeight','normal','FontSize',9);
            if j == 1, ylabel(ax,'Worst-case pattern time (ps)','Interpreter','latex'); end
            edge_labels(ax, res(j), yl);
        else
            hn = plot(ax,V0,res(j).En,'--','Color',[0.30 0.30 0.30],'LineWidth',0.95);
            xlabel(ax,'$V_0$ (V)','Interpreter','latex');
            if j == 1, ylabel(ax,'Worst-case energy (fJ)'); hN = hn; end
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
lgd = legend([hP hN hTO hDI], [labs {'nominal, own pulse','switch timeout','state validity failure'}], ...
             'Orientation','horizontal','NumColumns',3,'Box','off', ...
             'FontSize',7.8,'FontName','Times','Interpreter','tex');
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
ly1 = log10(yl(1)); ly2 = log10(yl(2));
ua  = (xa-xl(1))/(xl(2)-xl(1));  ub = (xb-xl(1))/(xl(2)-xl(1));
for c = -1 : spacing : 1
    u1 = max(ua, -c);  u2 = min(ub, 1-c);
    if u2 <= u1, continue; end
    uu = [u1 u2];  vv = uu + c;
    plot(ax, xl(1) + uu*(xl(2)-xl(1)), 10.^(ly1 + vv*(ly2-ly1)), ...
         '-', 'Color', col, 'LineWidth', 0.4);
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

function Rs=pattern_starts(p,cfg,k)
% Start resistances of the logic-0 operands for pattern k.
if k==0, Rs=hold_starts(p,cfg); else, Rs=p.Roff; end
end
