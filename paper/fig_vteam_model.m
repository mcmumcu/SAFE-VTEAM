function fig_vteam_model
% FIG_VTEAM_MODEL  Four-panel VTEAM characteristics figure (fig:vteam_model),
% with an independent-simulator cross-check overlaid on panels (b) and (c).
%
%   (a) state-transition law, |dx/dt| vs v, with the subthreshold dead zone
%   (b) resistance trajectories for representative SET / RESET amplitudes
%   (c) switching time vs applied amplitude   <- nominal counterpart of T*(V0)
%   (d) the same data vs relative overdrive   <- exposes the exponent alpha
%
% CROSS-VALIDATION. If set_sweep.csv and reset_sweep.csv are present in the
% working directory they are read and drawn as open markers over the
% quadrature curves. They are Probe exports of a PSpice parametric sweep of
% the same VTEAM subcircuit at the parameters below, one column of
% R(t) = V/I per stepped amplitude:
%
%       .STEP PARAM Vset   LIST  2.4  3.0  4.0
%       .STEP PARAM Vreset LIST -2.0 -2.5 -3.5
%
% The console table reports, per amplitude, the completion time of each
% implementation, their relative deviation, and the effective threshold the
% SPICE result implies when k, alpha and the window are held nominal. That
% last column is the useful diagnostic. Because the overdrive enters
% Eq. (tsw_closed) to the power alpha, a small difference in how the two
% implementations define the threshold is amplified at low overdrive and
% decays at high overdrive, and it leaves the implied threshold constant
% across amplitudes. A disagreement in k, in the window, or in the series
% resistance would leave a different signature.
%
% A pinched-hysteresis panel is not used: with R_OFF/R_ON = 300 the HRS
% lobe is three orders of magnitude below the LRS lobe, so a triangular
% sweep renders as the LRS ohmic line. In panel (d), because
% t ~ (v/V_th - 1)^(-alpha), both branches become parallel lines of slope
% -alpha, and their vertical separation is the ratio k_ON/k_OFF, which
% panel (c) cannot show because the two thresholds differ by a factor of
% five.
%
% Panels (b)-(d) are evaluated by quadrature, not by time stepping: at
% constant applied voltage the state equation is separable,
%       dx/dt = K(V) f(x)   ->   t(x) = int ds / (K(V) f(s)).
%
% Convention (Eq. vteam_state of the article):
%   x = 0 -> LRS (R_ON), x = 1 -> HRS (R_OFF)
%   v >= V_ON  > 0 : SET   (x decreases, k_ON < 0)
%   v <= V_OFF < 0 : RESET (x increases, k_OFF > 0)

% ---------------------------------------------------------------- params
p.Ron  = 1e3;    p.Roff = 300e3;
p.von  = 1.5;    p.voff = -0.3;
p.D    = 3e-9;
p.kon  = -216.2; p.koff = 0.091;             % m/s
p.aon  = 4;      p.aoff = 4;
p.pwin = 10;
p.konx = p.kon/p.D;  p.koffx = p.koff/p.D;   % s^-1

% Write/output acceptance band: 0.1 % of the span, the state band of
% Fig. 1. It must match the band used to read the SPICE columns.
eps_band = 1e-3;
p.xset = eps_band;  p.xrst = 1 - eps_band;

% Amplitudes. Both lists are those of the PSpice parametric sweep, so every
% trajectory drawn in panel (b) has a cross-check available.
Vset = [2.4 3.0 4.0];   Vrst = [-2.0 -2.5 -3.5];

S.set   = readSpice('set_sweep.csv',   Vset, p, 'SET'  );
S.reset = readSpice('reset_sweep.csv', Vrst, p, 'RESET');
reportSpice(S, p);

figure('WindowStyle','normal','Units','centimeters','Position',[2 2 20 15],'Color','w');
tl = tiledlayout(2,2,'TileSpacing','compact','Padding','compact');

% ------------------------------------------------------------- panel (a)
vv = linspace(-4,4,2001);
r  = zeros(size(vv));
iS = vv >= p.von;   iR = vv <= p.voff;
r(iS) = abs(p.konx  * (vv(iS)/p.von  - 1).^p.aon );    % f(x) = 1 at x = 0.5
r(iR) = abs(p.koffx * (vv(iR)/p.voff - 1).^p.aoff);

nexttile; hold on; box on;
patch([p.voff p.von p.von p.voff],[1e-2 1e-2 1e13 1e13], ...
      [0.90 0.90 0.90],'EdgeColor','none','HandleVisibility','off');
plot(vv(iR), r(iR),'LineWidth',1.4,'DisplayName','RESET branch');
plot(vv(iS), r(iS),'LineWidth',1.4,'DisplayName','SET branch');
set(gca,'YScale','log','Layer','top'); ylim([1e-2 1e13]);
xline(p.voff,':','HandleVisibility','off');
xline(p.von ,':','HandleVisibility','off');
text(mean([p.voff p.von]),1e9,'subthreshold', ...
     'HorizontalAlignment','center','FontSize',8);  
xlabel('v (V)'); ylabel('|dx/dt| (s^{-1})');
title('(a) state-transition law','FontWeight','normal');
legend('Location','south','FontSize',7,'Box','off');

% ------------------------------------------------------------- panel (b)
nexttile; hold on; box on;
hb = gobjects(0);
for V = Vset
    [t,x] = trajectory(V,p);
    hb(end+1) = plot(t*1e9, rmap(x,p)/1e3,'LineWidth',1.2, ...
         'DisplayName',sprintf('%.1f V',V)); %#ok<AGROW>
end
for V = Vrst
    [t,x] = trajectory(V,p);
    hb(end+1) = plot(t*1e9, rmap(x,p)/1e3,'--','LineWidth',1.2, ...
         'DisplayName',sprintf('%.1f V',V)); %#ok<AGROW>
end

% SPICE trajectories, subsampled so the markers read as a check rather than
% as a second curve, each drawn in the colour of its own quadrature line.
overlayTraj(S.set,   hb(1:numel(Vset)));
overlayTraj(S.reset, hb(numel(Vset)+1:end));

set(gca,'XScale','log','YScale','log');
xlim([1e-5 1e0]); ylim([0.8 400]);
xlabel('t (ns)'); ylabel('R (k\Omega)');
title('(b) SET / RESET trajectories','FontWeight','normal');
legend(hb,'Location','east','FontSize',6.5,'Box','off');

% ------------------------------------------------------------- panel (c)
Vs = logspace(log10(p.von *1.005), log10(5), 200);
Vr = -logspace(log10(abs(p.voff)*1.005), log10(4), 200);
tS = arrayfun(@(V) tswitch(V,p), Vs);
tR = arrayfun(@(V) tswitch(V,p), Vr);

nexttile; hold on; box on;
plot(Vs,      tS,'LineWidth',1.4,'DisplayName','SET');
plot(abs(Vr), tR,'--','LineWidth',1.4,'DisplayName','RESET (|V|)');
if ~isempty(S.set)
    plot(abs([S.set.V]), [S.set.t],'ko','MarkerSize',5,'LineWidth',1.0, ...
         'DisplayName','PSpice');
end
if ~isempty(S.reset)
    plot(abs([S.reset.V]), [S.reset.t],'ko','MarkerSize',5, ...
         'LineWidth',1.0,'HandleVisibility','off');
end
set(gca,'XScale','log','YScale','log');
xline(p.von,':','HandleVisibility','off');
xline(abs(p.voff),':','HandleVisibility','off');
xlabel('|V_{applied}| (V)'); ylabel('t_{switch} (s)');
title('(c) switching time vs amplitude','FontWeight','normal');
legend('Location','northeast','FontSize',7,'Box','off');

% ------------------------------------------------------------- panel (d)
% Same data, plotted against relative overdrive. Both branches collapse
% onto parallel lines of slope -alpha; the offset between them is the
% k_ON / k_OFF ratio and is the quantity panel (c) cannot show.
odS = Vs/p.von  - 1;
odR = Vr/p.voff - 1;

nexttile; hold on; box on;
plot(odS, tS,'LineWidth',1.4,'DisplayName','SET');
plot(odR, tR,'--','LineWidth',1.4,'DisplayName','RESET');
set(gca,'XScale','log','YScale','log');
xlabel('|v / V_{th} - 1|'); ylabel('t_{switch} (s)');
title('(d) switching time vs overdrive','FontWeight','normal');
legend('Location','northeast','FontSize',7,'Box','off');

% slope annotation, drawn as a short reference line of gradient -alpha
xr = [0.02 0.2];
yr = tS(find(odS >= xr(1),1)) * (xr/xr(1)).^(-p.aon);
plot(xr, yr, 'k:', 'LineWidth',1.0, 'HandleVisibility','off');
% Label below the line, away from the SET curve, at the legend font size.
text(xr(1), yr(2)/10, sprintf('slope $=-\\alpha=-%d$',p.aon), ...
     'Interpreter','latex','FontSize',9,'VerticalAlignment','top', ...
     'HorizontalAlignment','left');

fprintf('k_ON / k_OFF = %.0f  (vertical offset of panel d)\n', ...
        abs(p.kon/p.koff));

exportgraphics(tl,'fig_vteam_model.pdf','ContentType','vector');
fprintf('written fig_vteam_model.pdf\n');
end

% ======================================================================
%  SPICE CROSS-CHECK
% ======================================================================

function S = readSpice(file, amps, p, dir)
% Read a Probe comma-separated export of a parametric sweep: column 1 is
% time, the remaining columns are R(t) = V/I, one per stepped amplitude in
% the order of the value list. Returns an empty struct array when the file
% is absent, so the figure still builds without the cross-check.

S = struct('V',{},'t',{},'tq',{},'dev',{},'vth',{},'tr',{},'Rr',{});

if ~isfile(file)
    fprintf('%-16s not found; cross-check skipped for %s\n', file, dir);
    return
end

D = readmatrix(file);
D = D(:, 1:1+numel(amps));
D = D(all(isfinite(D),2), :);
t = D(:,1);

span = p.Roff - p.Ron;
if strcmp(dir,'SET'), Rth = p.Ron + p.xset*span;
else,                 Rth = p.Ron + p.xrst*span;
end

for i = 1:numel(amps)
    R = D(:,1+i);

    if strcmp(dir,'SET'), k = find(R <= Rth, 1);
    else,                 k = find(R >= Rth, 1);
    end

    if isempty(k) || k < 2
        ts = NaN;
    else
        % The same linear interpolation between bracketing samples as
        % Eq. (cross_interpolation), so both implementations are read off
        % their trajectories by an identical rule.
        ts = t(k-1) + (Rth - R(k-1))/(R(k) - R(k-1))*(t(k) - t(k-1));
    end

    S(i).V   = amps(i);
    S(i).t   = ts;
    S(i).tq  = tswitch(amps(i), p);
    S(i).dev = 100*(ts - S(i).tq)/S(i).tq;
    S(i).vth = impliedThreshold(amps(i), ts, p, dir);
    S(i).tr  = t;
    S(i).Rr  = R;
end
end


function vth = impliedThreshold(V, ts, p, dir)
% The threshold a measured completion time implies when k, alpha and the
% window are held at their nominal values. Inverting Eq. (tsw_closed),
%       |V/Vth - 1| = ( C D / (|k| t) )^(1/alpha).
if ~isfinite(ts), vth = NaN; return; end
if strcmp(dir,'SET'), k = abs(p.kon);  a = p.aon;  xa = 1; xb = p.xset;
else,                 k = abs(p.koff); a = p.aoff; xa = 0; xb = p.xrst;
end
C  = abs(integral(@(s) 1./windowDir(s,dir,p), xa, xb, ...
                  'RelTol',1e-10,'AbsTol',1e-16));
od = (C*p.D/(k*ts))^(1/a);
vth = V/(1 + od);
end


function reportSpice(S, p)
% Console table, reported per amplitude rather than pooled, because the
% trend of the deviation with amplitude is what identifies its cause.
if isempty(S.set) && isempty(S.reset), return; end

fprintf('\n%s\n', repmat('-',1,74));
fprintf(' INDEPENDENT-SIMULATOR CROSS-CHECK (PSpice vs quadrature)\n');
fprintf(' acceptance band: %.1f%% of the span, both implementations\n', ...
        100*p.xset);
fprintf('%s\n', repmat('-',1,74));
fprintf(' %-6s %6s %15s %15s %9s %11s\n', ...
        'branch','V (V)','quadrature','PSpice','dev (%)','V_th,eff');

mx = 0;
for f = {'set','reset'}
    A = S.(f{1});
    for i = 1:numel(A)
        fprintf(' %-6s %6.2f %12.4f ps %12.4f ps %8.2f %10.4f\n', ...
                upper(f{1}), A(i).V, A(i).tq*1e12, A(i).t*1e12, ...
                A(i).dev, A(i).vth);
        if isfinite(A(i).dev), mx = max(mx, abs(A(i).dev)); end
    end
end
fprintf('%s\n', repmat('-',1,74));
fprintf(' maximum |deviation| = %.2f %%\n', mx);
fprintf([' A deviation that falls with amplitude, together with an implied\n' ...
         ' threshold that is constant across amplitudes, indicates a\n' ...
         ' difference in the threshold definition rather than in k, in the\n' ...
         ' window function, or in the series resistance.\n']);
fprintf('%s\n\n', repmat('-',1,74));
end


function overlayTraj(A, hLines)
% Draw a subsampled SPICE trajectory over each quadrature curve, in the
% colour of that curve, as open markers.
for i = 1:numel(A)
    if isempty(A(i).tr), continue; end
    t = A(i).tr;  R = A(i).Rr;
    m = t > 0 & isfinite(R);
    t = t(m);  R = R(m);
    if numel(t) < 10, continue; end
    idx = unique(round(logspace(0, log10(numel(t)), 14)));
    plot(t(idx)*1e9, R(idx)/1e3, 'o', ...
         'MarkerSize',3.2, 'LineWidth',0.7, ...
         'Color', hLines(i).Color, 'MarkerFaceColor','none', ...
         'HandleVisibility','off');
end
end


function f = windowDir(x,dir,p)
% The same window, selected by direction rather than by amplitude, for use
% where no amplitude is in scope.
x = min(max(x,0),1);
if strcmp(dir,'SET'), f = 1 - (x - 1).^(2*p.pwin);
else,                 f = 1 - x.^(2*p.pwin);
end
end

% ======================================================================
%  MODEL
% ======================================================================

function R = rmap(x,p)
R = p.Ron + (p.Roff - p.Ron).*x;
end

function [K, x0, xend] = branch(V,p)
% Constant prefactor K(V) and the integration limits for this polarity.
if V >= p.von
    K = p.konx  * (V/p.von  - 1)^p.aon;    x0 = 1; xend = p.xset;
elseif V <= p.voff
    K = p.koffx * (V/p.voff - 1)^p.aoff;   x0 = 0; xend = p.xrst;
else
    K = 0; x0 = NaN; xend = NaN;
end
end

function f = window(x,V,p)
% Biolek-type window: vanishes only at the rail the state is approaching.
x = min(max(x,0),1);
if V >= p.von, f = 1 - (x - 1).^(2*p.pwin);   % SET,   x -> 0
else,          f = 1 - x.^(2*p.pwin);         % RESET, x -> 1
end
end

function ts = tswitch(V,p)
[K,x0,xend] = branch(V,p);
if K == 0, ts = NaN; return; end
ts = abs(integral(@(s) 1./(K*window(s,V,p)), x0, xend, ...
                  'RelTol',1e-10,'AbsTol',1e-16));
end

function [t,x] = trajectory(V,p)
% t(x) by cumulative quadrature, sampled densely near the destination rail.
% The endpoint stops short of the rail itself, where the window vanishes
% and the integrand diverges.
K = branch(V,p);
if V >= p.von
    x = [1, sort(1 - logspace(-4, log10(0.995), 600),'descend')];   % 1 -> 0.005
else
    x = [0, sort(    logspace(-4, log10(0.995), 600),'ascend' )];   % 0 -> 0.995
end
x = min(max(x,0),1);
g = 1./(K*window(x,V,p));
t = abs(cumtrapz(x,g));
t = t(2:end);  x = x(2:end);      % drop the t = 0 sample rather than fake it
end