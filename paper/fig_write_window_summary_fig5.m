function fig_write_window_summary()
% =========================================================================
%  WRITE-WINDOW TOLERANCE SUMMARY  (SET / RESET, per-family)
%
%  For each tolerance family (Ron-Roff, Von-Voff, kon-koff, alphaon-alphaoff):
%     1) per-voltage worst-case write time over all corners of that family
%     2) energy re-evaluated at that same per-voltage worst-case duration
%  Output: two 2x4 figures (top row = time, bottom row = energy).
%
%  Design constraints (fixed by the paper):
%     write-time budget  Tmax = 1 ns
%     voltage ceiling    |V|  = 4 V
%     target             within deltaInit = 0.01 ohm of the corner's own
%                        endpoint (exact initialization)
%
%  EXACT INITIALIZATION.
%  The acceptance criterion is the endpoint itself:
%
%      SET   : R(T) <= Ron  + deltaInit
%      RESET : R(T) >= Roff - deltaInit,      deltaInit = 0.01 ohm.
%
%  In MAGIC every logic-1 operand of a computation is a device left by the
%  preset, so the preset residual is passed on as an input resistance; a
%  residual of 0.01 ohm costs < 0.02 ps of compute time. The
%  state-resolution floor in step_size follows the criterion.
%
%  The script also evaluates the selected programming pulses on the joint
%  corners of the parameters acting on each branch (32 for SET: Ron, Roff,
%  von, kon, alphaon; 32 for RESET: Ron, Roff, voff, koff, alphaoff) with
%  the topology of the full-adder preset (one device in series with the
%  switch resistances), by exact quadrature of the autonomous state
%  equation. This reproduces the preset widths used in the FA scripts.
%
%  Numerics: adaptive time stepping. The step is limited both by an absolute
%  fraction of the state range and by a fraction of the REMAINING distance to
%  the destination rail. The second limit is what makes the result converge:
%  near the rail the dynamics are ds/dt ~ -lambda*s, so a constant relative
%  step is required there.
%
%  CORNER COUNTS. During SET both devices see
%  vmem > 0, so the voff/koff/alphaoff branch of the VTEAM equation is never
%  evaluated and those parameters cannot influence the SET result. The same
%  holds for von/kon/alphaon during RESET. Only Ron-Roff is
%  two-dimensional for both operations. The corner sets below are pruned
%  accordingly: 9 combinations for Ron-Roff and 3 for the other three
%  families. Pruning changes no result: the resistance family has nine
%  corners and the other families three.
% =========================================================================

clc; close all;

%% ---------------- configuration -----------------------------------------
cfg.Tmax     = 1e-9;      % write-time budget
cfg.deltaInit = 0.01;     % ohm: exact-initialization target
% Selected programming pulses, checked on the joint corners at the end.
cfg.VsetSel   = +3.0;     % V
cfg.VresetSel = -2.5;     % V
cfg.fracAbs  = 5e-3;      % max state change per step, fraction of full range
cfg.fracRel  = 2e-2;      % max step, fraction of distance to destination rail
cfg.dtMax    = 5e-12;
cfg.dtMin    = 1e-17;
cfg.Rsw      = 2;         % series switch resistance, each side

cfg.Vset   =  2.00 : 0.02 :  4.00;   % SET sweep,   signed (V)
cfg.Vreset = -4.00 : 0.03 : -1.00;   % RESET sweep, signed (V), ascending

cfg.outDir   = 'paper_figs';
cfg.saveFigs = true;
cfg.saveData = true;

%% ---------------- nominal VTEAM parameters ------------------------------
p.Ron = 1e3;   p.Roff = 300e3;
p.von = 1.5;   p.voff = -0.3;
p.alphaon = 4; p.alphaoff = 4;
p.kon = -216.2; p.koff = 0.091;
p.won = 0;     p.woff = 3e-9;
p.deltav = 0.1; p.pwin = 10;

%% ---------------- tolerance families ------------------------------------
fam(1) = mkfam('ron_roff','Ron','Roff',[0.85 1.00 1.15],[0.70 1.00 1.30], ...
               '$R_{\mathrm{ON}}$--$R_{\mathrm{OFF}}$');
fam(2) = mkfam('von_voff','von','voff',[0.85 1.00 1.15],[0.70 1.00 1.30], ...
               '$V_{\mathrm{ON}}$--$V_{\mathrm{OFF}}$');
fam(3) = mkfam('kon_koff','kon','koff',[0.85 1.00 1.15],[0.70 1.00 1.30], ...
               '$k_{\mathrm{ON}}$--$k_{\mathrm{OFF}}$');
fam(4) = mkfam('alphaon_alphaoff','alphaon','alphaoff', ...
               [0.85 1.00 1.15],[0.70 1.00 1.30], ...
               '$\alpha_{\mathrm{ON}}$--$\alpha_{\mathrm{OFF}}$');

if ~exist(cfg.outDir,'dir'), mkdir(cfg.outDir); end

%% ---------------- sweeps -------------------------------------------------
t0 = tic;
R.SET   = run_sweep(p, cfg, fam, 'SET',   cfg.Vset);
R.RESET = run_sweep(p, cfg, fam, 'RESET', cfg.Vreset);
fprintf('\nsweep time: %.1f s\n', toc(t0));

print_summary(R, fam, cfg);
J = joint_init_check(p, cfg);

%% ---------------- figures ------------------------------------------------
fSET   = draw_panel(R.SET,   fam, cfg.Vset,   '$V_{\mathrm{SET}}$ (V)', ...
                    [0.122 0.373 0.663]);
fRESET = draw_panel(R.RESET, fam, cfg.Vreset, '$V_{\mathrm{RESET}}$ (V)', ...
                    [0.753 0.314 0.118]);

if cfg.saveFigs
    export_fig_pair(fSET,   fullfile(cfg.outDir,'fig_write_window_SET'));
    export_fig_pair(fRESET, fullfile(cfg.outDir,'fig_write_window_RESET'));
end
if cfg.saveData
    save(fullfile(cfg.outDir,'fig_write_window_data.mat'),'R','p','cfg','fam','J');
end
fprintf('done.\n');
end

%% ========================================================================
%  SWEEP
%% ========================================================================
function out = run_sweep(p0, cfg, fam, op, Vgrid)
nV = numel(Vgrid);
out = struct('name',{},'nCorner',{},'Tw',{},'Ew',{},'Tn',{},'En',{}, ...
             'vlo',{},'vhi',{},'nGap',{});

for k = 1:numel(fam)
    cs = build_corners(fam(k), op);
    Tw = nan(1,nV); Ew = nan(1,nV); Tn = nan(1,nV); En = nan(1,nV);

    for i = 1:nV
        V = Vgrid(i);   % grid is signed: positive for SET, negative for RESET

        % --- per-voltage worst-case time over this family's corners ------
        tc = nan(1,numel(cs));
        for c = 1:numel(cs)
            tc(c) = cross_time(apply_corner(p0,cs(c)), cfg, V, op);
        end
        if any(~isfinite(tc)), continue; end   % admission: ALL corners valid
        Tw(i) = max(tc);

        % --- energy re-evaluated at that common duration -----------------
        ec = nan(1,numel(cs));
        for c = 1:numel(cs)
            ec(c) = energy_over(apply_corner(p0,cs(c)), cfg, V, Tw(i));
        end
        Ew(i) = max(ec);

        % --- nominal reference -------------------------------------------
        tn = cross_time(p0, cfg, V, op);
        if isfinite(tn)
            Tn(i) = tn;  En(i) = energy_over(p0, cfg, V, tn);
        end
    end

    ok = isfinite(Tw);
    out(k).name    = fam(k).name;
    out(k).nCorner = numel(cs);
    out(k).Tw = Tw*1e12;  out(k).Ew = Ew*1e15;      % ps, fJ
    out(k).Tn = Tn*1e12;  out(k).En = En*1e15;
    if any(ok)
        out(k).vlo = min(Vgrid(ok));  out(k).vhi = max(Vgrid(ok));
    else
        out(k).vlo = NaN;  out(k).vhi = NaN;
    end

    % Contiguity of the admitted set. The reported window is quoted as a
    % single pair, which would silently span a hole; count the runs so the
    % claim can be checked rather than assumed.
    out(k).nGap = count_runs(ok) - 1;

    fprintf('  %-18s %-5s  %d corners, valid at %d/%d voltages\n', ...
            fam(k).name, op, numel(cs), sum(ok), nV);

    if out(k).nGap > 0
        warning(['%s / %s: the admitted set is NOT contiguous (%d ' ...
                 'disjoint runs). A single [vlo, vhi] pair must not be ' ...
                 'quoted for this family.'], ...
                 op, fam(k).name, out(k).nGap + 1);
    end
end
end

function n = count_runs(ok)
% Number of maximal runs of true in a logical vector.
ok = logical(ok(:)).';
if ~any(ok), n = 0; return; end
n = sum(diff([false ok]) == 1);
end

%% ========================================================================
%  ADAPTIVE VTEAM CORE
%% ========================================================================
function t = cross_time(p, cfg, V, op)
% Time at which the switching device reaches its own endpoint to within
% cfg.deltaInit (exact initialization), NaN on timeout.
isSet = strcmp(op,'SET');
x1 = p.won;  x2 = p.woff;                 % device 1 held, device 2 switches
if isSet, th = p.Ron + cfg.deltaInit;
else,     th = p.Roff - cfg.deltaInit; end
if isSet, prev = memR(x2,p); else, prev = memR(x1,p); end

t = 0; tPrev = 0; n = 0; tOut = NaN;
while t < cfg.Tmax
    r1 = memR(x1,p);  r2 = memR(x2,p);
    req  = r1*r2/(r1+r2);
    vmem = V/(2*cfg.Rsw + req)*req;

    if isSet, cur = r2; else, cur = r1; end
    if n >= 1
        if isSet, hit = (prev > th) && (cur <= th);
        else,     hit = (prev < th) && (cur >= th); end
        if hit
            if isSet, a = (prev-th)/max(prev-cur,eps);
            else,     a = (th-prev)/max(cur-prev,eps); end
            tOut = tPrev + a*(t-tPrev);
            break
        end
    end
    prev = cur;  tPrev = t;

    d1 = dxdt(vmem,x1,p);  d2 = dxdt(vmem,x2,p);
    h  = step_size(d1,d2,x1,x2,p,cfg);
    x1 = min(max(x1+d1*h, p.won), p.woff);
    x2 = min(max(x2+d2*h, p.won), p.woff);
    t  = t + h;  n = n + 1;
end
t = tOut;
end

function E = energy_over(p, cfg, V, Twrite)
% Memristor-only energy (both devices, switch resistance excluded) over a
% fixed duration Twrite.
x1 = p.won;  x2 = p.woff;  t = 0;  E = 0;
while t < Twrite
    r1 = memR(x1,p);  r2 = memR(x2,p);
    req  = r1*r2/(r1+r2);
    vmem = V/(2*cfg.Rsw + req)*req;
    d1 = dxdt(vmem,x1,p);  d2 = dxdt(vmem,x2,p);
    h  = min(step_size(d1,d2,x1,x2,p,cfg), Twrite - t);
    if h <= 0, break; end
    E  = E + (vmem^2/r1 + vmem^2/r2)*h;
    x1 = min(max(x1+d1*h, p.won), p.woff);
    x2 = min(max(x2+d2*h, p.won), p.woff);
    t  = t + h;
end
end

function h = step_size(d1,d2,x1,x2,p,cfg)
rng = p.woff - p.won;

% State resolution matched to the target: the device must end within
% deltaInit of the rail, i.e. deltaInit/(Roff-Ron) of the state range, so
% the floor is 0.3 of that.
sFloor = 0.3*cfg.deltaInit/(p.Roff - p.Ron);

h  = cfg.dtMax;
dd = [d1 d2];  xx = [x1 x2];
for i = 1:2
    if dd(i) == 0, continue; end
    if dd(i) < 0, dist = xx(i) - p.won; else, dist = p.woff - xx(i); end
    dist = max(dist, sFloor*rng);
    h = min([h, cfg.fracAbs*rng/abs(dd(i)), cfg.fracRel*dist/abs(dd(i))]);
end
h = max(h, cfg.dtMin);
end

function dx = dxdt(Vm, x, p)
s = min(max((x-p.won)/(p.woff-p.won),0),1);
if Vm > p.von
    g  = smoothgate(Vm, p.von-p.deltav, p.von, true);
    dx = (1-(s-1)^(2*p.pwin))*g*p.kon*((Vm/p.von)-1)^p.alphaon;
elseif Vm < p.voff
    g  = smoothgate(Vm, p.voff, p.voff+p.deltav, false);
    dx = (1-s^(2*p.pwin))*g*p.koff*((Vm/p.voff)-1)^p.alphaoff;
else
    dx = 0;
end
end

function y = smoothgate(v, vL, vH, rising)
if v <= vL
    z = 0;
elseif v >= vH
    z = 1;
else
    u = (v-vL)/(vH-vL);  z = u^2*(3-2*u);
end
if rising, y = z; else, y = 1-z; end
end

function R = memR(x,p)
s = min(max((x-p.won)/(p.woff-p.won),0),1);
R = p.Ron + (p.Roff-p.Ron)*s;
end

%% ========================================================================
%  CORNERS
%% ========================================================================
function f = mkfam(name,setField,resetField,setMult,resetMult,label)
f = struct('name',name,'setField',setField,'resetField',resetField, ...
           'setMult',setMult,'resetMult',resetMult,'label',label);
end

function cs = build_corners(f, op)
% Ron-Roff is 2-D for both operations. For the other families the
% ON-side parameters are inert during RESET and the OFF-side ones during SET,
% so only the active dimension is swept (see header note). This is why the
% corner count is 9 for the resistance family and 3 for the others.
cs = struct('flds',{},'mults',{});
if strcmp(f.name,'ron_roff')
    for a = f.setMult
        for b = f.resetMult
            cs(end+1) = struct('flds',{{f.setField,f.resetField}}, ...
                               'mults',[a b]); %#ok<AGROW>
        end
    end
else
    if strcmp(op,'SET'), fld = f.setField; ms = f.setMult;
    else,                fld = f.resetField; ms = f.resetMult; end
    for a = ms
        cs(end+1) = struct('flds',{{fld}},'mults',a); %#ok<AGROW>
    end
end
end

function p = apply_corner(p0, c)
p = p0;
for i = 1:numel(c.mults)
    p.(c.flds{i}) = p0.(c.flds{i}) * c.mults(i);
end
end

%% ========================================================================
%  FIGURE
%% ========================================================================
function fig = draw_panel(res, fam, Vgrid, xlab, col)
fig = figure('Color','w','Units','centimeters', ...
             'Position',[1 1 17.8 9.8],'PaperPositionMode','auto', ...
             'Renderer','painters');
tl = tiledlayout(fig,2,4,'TileSpacing','compact','Padding','compact');

ylT = common_lims([[res.Tw] [res.Tn]]);
ylE = common_lims([[res.Ew] [res.En]]);
letters = 'abcdefgh';

for j = 1:numel(res)
    for row = 1:2
        ax = nexttile(tl, (row-1)*4 + j); hold(ax,'on');
        if row == 1
            yw = res(j).Tw; yn = res(j).Tn; yl = ylT;
            ylab = 'Worst-case time (ps)';
        else
            yw = res(j).Ew; yn = res(j).En; yl = ylE;
            ylab = 'Worst-case energy (fJ)';
        end

        % invalid regions (not every corner of this family completes in Tmax).
        % SET closes on the low-voltage side, RESET on the low-|V| (right) side,
        % so both edges are handled generically.
        vlo = res(j).vlo;  vhi = res(j).vhi;
        edges = [Vgrid(1) vlo; vhi Vgrid(end)];
        for e = 1:2
            a = edges(e,1); b = edges(e,2);
            if isfinite(a) && isfinite(b) && b > a
                patch(ax,[a b b a],[yl(1) yl(1) yl(2) yl(2)], ...
                      [0.90 0.90 0.90],'EdgeColor','none');
            end
        end
        for v = [vlo vhi]
            if isfinite(v) && v > Vgrid(1) && v < Vgrid(end)
                plot(ax,[v v],yl,'--','Color',[0.40 0.40 0.40],'LineWidth',0.7);
            end
        end

        hW = plot(ax, Vgrid, yw, '-',  'Color',col,            'LineWidth',1.6);
        hN = plot(ax, Vgrid, yn, '--', 'Color',[0.30 0.30 0.30],'LineWidth',0.95);
        if j == 1 && row == 1, hLeg = [hW hN]; end

        set(ax,'YScale','log','Layer','top','Box','on');
        xlim(ax,[Vgrid(1) Vgrid(end)]); ylim(ax,yl);
        grid(ax,'on'); ax.GridAlpha = 0.28;
        ax.YMinorGrid = 'on'; ax.MinorGridAlpha = 0.11;
        ax.XMinorGrid = 'off';
        ax.FontName = 'Times'; ax.FontSize = 8.1;
        ax.LineWidth = 0.75; ax.TickDir = 'out';

        if row == 1
            title(ax, sprintf('%s (%d corners)', fam(j).label, ...
                  res(j).nCorner), 'Interpreter','latex', ...
                  'FontWeight','normal','FontSize',9);
            xmid = (Vgrid(1)+Vgrid(end))/2;
            for v = [vlo vhi]
                if ~(isfinite(v) && v > Vgrid(1) && v < Vgrid(end)), continue; end
                if v > xmid, ha = 'right'; txt = sprintf('%.2f V  ', v);
                else,        ha = 'left';  txt = sprintf('  %.2f V', v); end
                text(ax, v, yl(1), txt, 'VerticalAlignment','bottom', ...
                     'HorizontalAlignment',ha,'FontSize',6.8, ...
                     'Color',[0.30 0.30 0.30],'FontName','Times');
            end
        else
            xlabel(ax, xlab, 'Interpreter','latex');
        end
        if j == 1, ylabel(ax, ylab); else, ax.YTickLabel = []; end
        if row == 1, ax.XTickLabel = []; end

        text(ax,0.965,0.945,sprintf('(%s)',letters((row-1)*4+j)), ...
             'Units','normalized','HorizontalAlignment','right', ...
             'VerticalAlignment','top','FontWeight','bold','FontSize',8.2, ...
             'FontName','Times');
    end
end

lgd = legend(hLeg, {'worst case (all corners)','nominal'}, ...
             'Orientation','horizontal','Box','off','FontSize',8, ...
             'FontName','Times');
lgd.Layout.Tile = 'south';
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

function export_fig_pair(f, base)
exportgraphics(f,[base '.pdf'],'ContentType','vector','BackgroundColor','white');
exportgraphics(f,[base '.png'],'Resolution',600,'BackgroundColor','white');
end

%% ========================================================================
%  CONSOLE SUMMARY (numbers for the paper table)
%% ========================================================================
function print_summary(R, fam, cfg)
ops  = {'SET','RESET'};
grids = {cfg.Vset, cfg.Vreset};
fprintf(['\n=== write-window summary (Tmax = %.2g s, |V| <= %.1f V, ' ...
         'target = endpoint +/- %.3g ohm) ===\n'], ...
         cfg.Tmax, max(cfg.Vset), cfg.deltaInit);
fprintf(['    SET target %.2f ohm, RESET target %.2f ohm ' ...
         '(nominal rails)\n'], 1e3 + cfg.deltaInit, 300e3 - cfg.deltaInit);
for o = 1:2
    res = R.(ops{o}); g = grids{o};
    fprintf('\n%s\n', ops{o});
    fprintf('  %-18s %3s %16s %8s %11s %11s %9s %9s %5s\n', ...
            'family','nc','window (V)','at V','T* ps','E* fJ', ...
            'T*/Tnom','E*/Enom','gaps');
    for k = 1:numel(res)
        ok = isfinite(res(k).Tw);
        if ~any(ok)
            fprintf('  %-18s %3d   EMPTY\n', res(k).name, res(k).nCorner);
            continue
        end
        lo = min(g(ok)); hi = max(g(ok));
        % reference point = admitted voltage of largest magnitude (the fast
        % end of the window); with a signed RESET axis this is NOT g(end).
        idx = find(ok);
        [~, ii] = max(abs(g(idx)));
        i0 = idx(ii);
        fprintf(['  %-18s %3d [%5.2f, %5.2f] %8.2f %11.2f %11.2f ' ...
                 '%9.2f %9.2f %5d\n'], ...
                res(k).name, res(k).nCorner, lo, hi, g(i0), ...
                res(k).Tw(i0), res(k).Ew(i0), ...
                res(k).Tw(i0)/res(k).Tn(i0), ...
                res(k).Ew(i0)/res(k).En(i0), res(k).nGap);
    end
end
fprintf(['\nA nonzero entry in the gaps column means the window is not a ' ...
         'single interval\nand must not be quoted as one.\n\n']);
end

%% ========================================================================
%  JOINT-CORNER CHECK OF THE SELECTED PROGRAMMING PULSES
%% ========================================================================
function J = joint_init_check(p0, cfg)
% Topology of the full-adder preset: one device in series with 2*Rsw. At a
% fixed amplitude the state equation is autonomous and one-dimensional, so
% the time to reach the target is the exact quadrature
%       t = int ds / |ds/dt|,
% evaluated in u = ln(distance to the destination rail) because the window
% makes the approach to the rail exponential. The energy at the common
% pulse is integrated with ode45 at tight tolerances.
ops = {'SET', cfg.VsetSel, {'Ron','Roff','von','kon','alphaon'}, ...
       [0.85 0.70 0.85 0.85 0.85; 1.15 1.30 1.15 1.15 1.15];
       'RESET', cfg.VresetSel, {'Ron','Roff','voff','koff','alphaoff'}, ...
       [0.85 0.70 0.70 0.70 0.70; 1.15 1.30 1.30 1.30 1.30]};
fprintf('\n=== joint-corner check of the selected pulses (series topology) ===\n');
for o = 1:2
    op = ops{o,1};  V = ops{o,2};  flds = ops{o,3};  M = ops{o,4};
    nC = 2^numel(flds);
    tc = nan(nC,1);  Ipk = nan(nC,1);  q = cell(nC,1);
    for c = 1:nC
        pc = p0;
        for b = 1:numel(flds)
            pc.(flds{b}) = p0.(flds{b}) * M(1+bitget(c-1,b), b);
        end
        q{c} = pc;
        tc(c) = exact_time(pc, cfg, V, op);
        Ipk(c) = abs(V)/(pc.Ron + 2*cfg.Rsw);
    end
    [T, iw] = max(tc);
    E = nan(nC,1);
    for c = 1:nC, E(c) = energy_series(q{c}, cfg, V, op, T); end
    lbl = '';
    for b = 1:numel(flds)
        lbl = [lbl sprintf('%s x%.2f ', flds{b}, M(1+bitget(iw-1,b), b))]; %#ok<AGROW>
    end
    fprintf('  %-5s %+5.2f V : T = %.6f ns (slowest: %s)\n', op, V, T*1e9, strtrim(lbl));
    fprintf('                 peak current %.3f mA, worst device energy %.2f fJ\n', ...
            max(Ipk)*1e3, max(E)*1e15);
    J.(op) = struct('V',V,'T',T,'tc',tc,'E',E,'Ipeak',max(Ipk),'corner',strtrim(lbl));
end
end

function t = exact_time(p, cfg, V, op)
dR = p.Roff - p.Ron;  Rs = 2*cfg.Rsw;
dEnd = cfg.deltaInit/dR;                  % normalized distance at the target
isSet = strcmp(op,'SET');
% the smooth threshold factor is 1 here: the selected amplitudes keep the
% device voltage beyond the threshold for every corner (checked here)
vmin = V*p.Ron/(p.Ron + Rs);
if isSet, ok = vmin > p.von; else, ok = vmin < p.voff; end
if ~ok, t = NaN; return; end
f = @(u) exp(u)./series_rate(exp(u), p, V, Rs, isSet);   % dt/du, d = exp(u)
t = integral(f, log(dEnd), 0, 'RelTol',1e-12, 'AbsTol',1e-20);
end

function r = series_rate(d, p, V, Rs, isSet)
% |ds/dt| of one device in series with Rs, at normalized distance d from
% the destination rail (vectorized over d)
dR = p.Roff - p.Ron;  w = p.woff - p.won;
if isSet, s = d; else, s = 1 - d; end
R  = p.Ron + dR*s;
vm = V*R./(R + Rs);
if isSet
    r = abs((1-(s-1).^(2*p.pwin)) .* p.kon .* (vm/p.von-1).^p.alphaon)/w;
    r(vm <= p.von) = 0;
else
    r = abs((1-s.^(2*p.pwin)) .* p.koff .* (vm/p.voff-1).^p.alphaoff)/w;
    r(vm >= p.voff) = 0;
end
end

function E = energy_series(p, cfg, V, op, T)
Rs = 2*cfg.Rsw;  isSet = strcmp(op,'SET');
if isSet, s0 = 1; else, s0 = 0; end
opt = odeset('RelTol',1e-10,'AbsTol',[1e-16 1e-26]);
[~, y] = ode45(@(t,y) series_rhs(y, p, V, Rs, isSet), [0 T], [s0; 0], opt);
E = y(end,2);
end

function dy = series_rhs(y, p, V, Rs, isSet)
dR = p.Roff - p.Ron;  w = p.woff - p.won;
s = min(max(y(1),0),1);  R = p.Ron + dR*s;
I = V/(R + Rs);  vm = I*R;
if isSet && vm > p.von
    ds = (1-(s-1)^(2*p.pwin))*p.kon*(vm/p.von-1)^p.alphaon/w;
elseif ~isSet && vm < p.voff
    ds = (1-s^(2*p.pwin))*p.koff*(vm/p.voff-1)^p.alphaoff/w;
else
    ds = 0;
end
dy = [ds; abs(vm*I)];
end
