% replot_fig_joint_corner_bandEdge.m
% -------------------------------------------------------------------------
% Redraws Fig. 7 of the article (joint-corner results for NOT, NOR2 and
% NOR3) from the saved results of magic_logic_corner_analysis.m,
% corner_results_bandEdge.mat: LaTeX labels, panel letters in the titles
% and one shared legend below the tiles, so that no legend is drawn over
% the data.
%
% The analysis is not rerun. The plotting functions read the fields V, T,
% famT, Tnom, valid, famOK, E, star.V, CF.nFam and g.name of
% corner_results_bandEdge.mat.
%
% Output: fig_joint_corner_analysis_bandEdge.pdf next to this script
% (the file name used in the article).
% -------------------------------------------------------------------------
clear; clc;

here = fileparts(mfilename('fullpath'));
if isempty(here), here = pwd; end
resultFile = fullfile(here, 'corner_results_bandEdge.mat');
pdfFile    = fullfile(here, 'fig_joint_corner_analysis_bandEdge.pdf');

S = load(resultFile, 'R');

% The figure must be a free-standing 18 x 15 cm window when it is exported.
% If MATLAB docks new figures (DefaultFigureWindowStyle = 'docked'), the
% tiles are laid out for the docked panel while the PDF page is 18 x 15 cm,
% and the export shows only an enlarged corner of the figure. Undock it,
% fix its size and let the layout finish before exporting.
oldStyle = get(groot, 'DefaultFigureWindowStyle');
set(groot, 'DefaultFigureWindowStyle', 'normal');
fig = plotAll(S.R);
set(groot, 'DefaultFigureWindowStyle', oldStyle);
set(fig, 'WindowStyle','normal', 'Units','centimeters', 'Position',[2 2 18 15]);
drawnow; pause(0.5); drawnow;

exportgraphics(fig, pdfFile, 'ContentType','vector', 'BackgroundColor','white');
fprintf('Figure redrawn from %s\nSaved: %s\n', resultFile, pdfFile);


%% ======================================================================
%  PLOTS
%% ======================================================================
function fig = plotAll(R)
% Paper figure (3 rows x 3 gates):
%   row 1  common pulse T*(V0), Eq. (20): joint corners, paired families
%          replayed with a common pulse, nominal device
%   row 2  admissible amplitudes per paired family and for the joint set
%   row 3  worst-case device energy E*(V0), Eq. (22), at the joint pulse
% One shared legend under the tiles, LaTeX labels, panel letters in the
% titles so nothing is drawn over the data.
n  = numel(R);
fs = 8;
cJ = [0 0 0];            % joint corners
cF = [0.80 0.15 0.10];   % paired-family envelope
cN = [0.45 0.45 0.45];   % nominal device
cS = [0.00 0.60 0.20];   % selected operating point V*
famCol = [0.00 0.45 0.74; 0.49 0.18 0.56; 0.93 0.69 0.13; 0.30 0.75 0.93];
famLbl = {'$R_{\mathrm{ON}}$--$R_{\mathrm{OFF}}$', ...
          '$V_{\mathrm{ON}}$--$V_{\mathrm{OFF}}$', ...
          '$k_{\mathrm{ON}}$--$k_{\mathrm{OFF}}$', ...
          '$\alpha_{\mathrm{ON}}$--$\alpha_{\mathrm{OFF}}$'};
V  = R{1}.V;  xl = [V(1) V(end)];

% Energy row is zoomed onto the joint window (the only place E* exists),
% common to all three gates so the panels stay comparable.
okAny = false(size(V));
for i = 1:n, okAny = okAny | R{i}.valid; end
if any(okAny)
    dV  = V(2) - V(1);
    xlE = [min(V(okAny)) - dV, max(V(okAny)) + dV];
else
    xlE = xl;
end

fig = figure('Color','w','Units','centimeters','Position',[2 2 18 15]);
set(fig,'DefaultTextInterpreter','latex', ...
        'DefaultAxesTickLabelInterpreter','latex', ...
        'DefaultLegendInterpreter','latex');
tl = tiledlayout(fig, 3, n, 'TileSpacing','compact','Padding','compact');
letters = 'abcdefghi';

% ---- row 1: common pulse --------------------------------------------------
for i = 1:n
    r = R{i};
    ax = nexttile(tl, i); hold(ax,'on');
    plot(ax, r.V, r.T*1e12, '-o','Color',cJ,'LineWidth',1.4, ...
         'MarkerSize',2.5,'MarkerFaceColor',cJ);
    plot(ax, r.V, r.famT*1e12, '-', 'Color',cF,'LineWidth',1.2);
    plot(ax, r.V, r.Tnom*1e12, '--','Color',cN,'LineWidth',1.1);
    if ~isnan(r.star.V), xline(ax, r.star.V, '-', 'Color',cS,'LineWidth',1.0); end
    set(ax,'YScale','log'); ylim(ax,[1e2 2e4]);
    if i == 1, ylabel(ax,'Common pulse $T^{*}$ (ps)'); end
    styleAxis(ax, xl, 1.0:0.1:1.6, fs, sprintf('(%s) %s', letters(i), r.g.name), false);
end

% ---- row 2: admissible amplitudes -----------------------------------------
for i = 1:n
    r = R{i};
    ax = nexttile(tl, n+i); hold(ax,'on');
    nF = r.CF.nFam;
    for f = 1:nF
        drawIntervals(ax, r.V, r.famOK(:,f), nF+2-f, famCol(f,:), 2.2);
    end
    drawIntervals(ax, r.V, r.valid, 1, cJ, 3.2);
    if ~isnan(r.star.V), xline(ax, r.star.V, '-', 'Color',cS,'LineWidth',1.0); end
    ylim(ax,[0.4 nF+1.6]);  yticks(ax, 1:nF+1);
    if i == 1
        yticklabels(ax, [{'joint'} fliplr(famLbl(1:nF))]);
    else
        yticklabels(ax, {});
    end
    set(ax,'YGrid','off');
    xlabel(ax,'$V_0$ (V)');
    styleAxis(ax, xl, 1.0:0.1:1.6, fs, sprintf('(%s)', letters(n+i)), true);
end

% ---- row 3: worst-case energy at the joint pulse --------------------------
for i = 1:n
    r = R{i};
    ax = nexttile(tl, 2*n+i); hold(ax,'on');
    plot(ax, r.V, r.E*1e15, '-o','Color',cJ,'LineWidth',1.4, ...
         'MarkerSize',2.5,'MarkerFaceColor',cJ);
    if ~isnan(r.star.V), xline(ax, r.star.V, '-', 'Color',cS,'LineWidth',1.0); end
    if i == 1, ylabel(ax,'Worst-case energy $E^{*}$ (fJ)'); end
    xlabel(ax,'$V_0$ (V)');
    styleAxis(ax, xlE, round(xlE(1),2):0.04:xlE(2), fs, ...
              sprintf('(%s)', letters(2*n+i)), true);
end

% ---- shared legend: dummy handles in the last axes, nothing drawn ----------
vs = R{1}.star.V;
h = gobjects(0);
h(end+1) = plot(ax, nan, nan, '-o','Color',cJ,'LineWidth',1.4, ...
                'MarkerSize',2.5,'MarkerFaceColor',cJ,'DisplayName','joint corners');
h(end+1) = plot(ax, nan, nan, '-', 'Color',cF,'LineWidth',1.2, ...
                'DisplayName','paired families (common pulse)');
h(end+1) = plot(ax, nan, nan, '--','Color',cN,'LineWidth',1.1, ...
                'DisplayName','nominal');
h(end+1) = plot(ax, nan, nan, '-', 'Color',cS,'LineWidth',1.0, ...
                'DisplayName',sprintf('$V^{*}=%.2f$ V', vs));
for f = 1:numel(famLbl)
    h(end+1) = plot(ax, nan, nan, '-', 'Color',famCol(f,:),'LineWidth',2.2, ...
                    'DisplayName',famLbl{f}); %#ok<AGROW>
end
lg = legend(ax, h, 'NumColumns',4, 'Box','off', 'FontSize',fs);
lg.Layout.Tile = 'south';
end

function drawIntervals(ax, V, ok, y, col, lw)
% Valid voltages as markers joined by a bar over each contiguous run.
iv = mergeContiguous(V, ok);
for m = 1:size(iv,1)
    plot(ax, iv(m,:), [y y], '-', 'Color',col, 'LineWidth',lw);
end
plot(ax, V(ok), y*ones(1,sum(ok)), 'o', 'Color',col, 'MarkerSize',2.5, ...
     'MarkerFaceColor',col);
end

function styleAxis(ax, xl, xt, fs, ttl, showX)
xlim(ax, xl); box(ax,'on'); grid(ax,'on');
set(ax,'FontName','Times New Roman','FontSize',fs,'TickDir','out', ...
    'LineWidth',0.6,'GridAlpha',0.15,'Layer','top','XTick',xt);
if ~showX, set(ax,'XTickLabel',[]); end
title(ax, ttl, 'FontSize',fs, 'FontWeight','normal');
end

%% ======================================================================
%  HELPERS
%% ======================================================================
function iv = mergeContiguous(V, valid)
iv = zeros(0,2);
k = 1; n = numel(V);
while k <= n
    if valid(k)
        j = k;
        while j < n && valid(j+1), j = j+1; end
        iv(end+1,:) = [V(k), V(j)]; %#ok<AGROW>
        k = j+1;
    else
        k = k+1;
    end
end
end
