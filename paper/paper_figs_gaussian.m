function paper_figs_gaussian(R, PAR, MC, cfg)
% PAPER_FIGS_GAUSSIAN  Figs. 8 and 9 of the article from the
% truncated-Gaussian Monte Carlo results.
%
%   * Figure sizes equal the printed sizes in the article (16.0 cm for
%     Fig. 8, 7.85 cm for each half of Fig. 9), with 7 pt ticks and 8 pt
%     labels in Helvetica; Greek letters use the TeX interpreter.
%   * Fig. 8 shows the median and the P1-P99 interval of the worst-case
%     energy for every parameter on a linear axis.
%   * Fig. 9 shows the CDFs of the parameters whose coefficient of
%     variation exceeds cfg.paperFigs.cdfMinCVPct (default 1 %); the
%     other parameters and their CVs are printed.
%   * Figures are undocked, so 'Position' is honoured.
%   * Results are read from gaussian_compute_energy_results and the
%     figures are written to paper_figs_gaussian in the current folder.
%
%   USAGE (from the paper folder of the repository):
%       paper_figs_gaussian
% =========================================================================
%  PAPER FIGURES FROM THE TRUNCATED-GAUSSIAN MONTE CARLO STUDY
%
%  USAGE
%    paper_figs_gaussian(R, PAR, MC, cfg)   % right after the main script
%    paper_figs_gaussian                     % finds the data itself
%
%  TUNING (all optional, set before calling)
%    cfg.paperFigs.fontSize     = 9;      % base axis font, points
%    cfg.paperFigs.titleSize    = 10;     % panel titles
%    cfg.paperFigs.savePng      = false;  % also write a 600 dpi preview
%    cfg.paperFigs.cdfParams    = 'auto'; % or 'all'
%    cfg.paperFigs.cdfMinCVPct  = 1;      % panel threshold, percent
%    cfg.paperFigs.spreadLogX   = true;
% =========================================================================

if nargin < 4
    [R, PAR, MC, cfg] = locate_results();
end

cfg = fill_defaults(cfg);
cfg.outDir = 'paper_figs_gaussian';
cfg.paperFigs.latexTable = false;
cfg.paperFigs.paramPdf   = false;
cfg.paperFigs.spreadLogX = false;
cfg.paperFigs.fontSize   = 7;
cfg.paperFigs.titleSize  = 8;
if ~exist(cfg.outDir,'dir'), mkdir(cfg.outDir); end
oldStyle = get(groot,'DefaultFigureWindowStyle');
set(groot,'DefaultFigureWindowStyle','normal');
cleanupObj = onCleanup(@() set(groot,'DefaultFigureWindowStyle',oldStyle)); %#ok<NASGU>

sty = style_defs(cfg);

if cfg.paperFigs.spreadPlot, draw_spread(R, PAR, cfg, sty);      end
if cfg.paperFigs.cdfGrid,    draw_cdf_grid(R, PAR, cfg, sty);    end
if cfg.paperFigs.cvRanking,  draw_cv_ranking(R, PAR, cfg, sty);  end
if cfg.paperFigs.paramPdf,   draw_param_pdf(PAR, MC, cfg, sty);  end
if cfg.paperFigs.latexTable, write_latex_table(R, PAR, MC, cfg); end

print_paper_numbers(R, PAR, cfg);
end


%% ========================================================================
%  FIGURE 1 -- P1-P99 SPREAD OF E_worst
%% ========================================================================
function draw_spread(R, PAR, cfg, sty)

nP  = size(PAR,1);
nG  = numel(R);
lab = tex_labels();

% 1.15 cm per parameter row keeps the three gate intervals separated.
figH = 0.80*nP + 1.9;

fig = figure('Color','w','Units','centimeters','WindowStyle','normal', ...
             'Position',[1 1 16.0 figH],'PaperPositionMode','auto', ...
             'Renderer','painters');
ax = axes(fig); hold(ax,'on');

off = linspace(-0.26, 0.26, nG);
if nG == 1, off = 0; end

allVals = [];
hG = gobjects(1,nG);

for j = 1:nP

    % Alternating band behind every second row. Drawn first so it sits
    % under the data; it tracks rows across a wide axis far better than a
    % dense grid does.
    if mod(j,2) == 0
        patch(ax,[1e-9 1e9 1e9 1e-9],[j-0.5 j-0.5 j+0.5 j+0.5], ...
              [0.955 0.955 0.955],'EdgeColor','none','HandleVisibility','off');
    end

    for i = 1:nG

        e = R{i}.Eworst(:,j)*1e15;
        e = e(isfinite(e));
        if isempty(e), continue; end

        q1  = pct(e,1);
        q50 = pct(e,50);
        q99 = pct(e,99);
        allVals = [allVals; q1; q99]; %#ok<AGROW>

        y = j + off(i);
        c = sty.gates(min(i,size(sty.gates,1)),:);

        if q99 > q1*(1+1e-9)
            plot(ax,[q1 q99],[y y],'-','Color',c,'LineWidth',1.6);
            plot(ax,[q1 q1],[y-0.09 y+0.09],'-','Color',c,'LineWidth',1.1);
            plot(ax,[q99 q99],[y-0.09 y+0.09],'-','Color',c,'LineWidth',1.1);
        end

        % Median; an invariant metric shows as a dot without a bar.
        hh = plot(ax,q50,y,'o','MarkerSize',4.2, ...
                  'MarkerFaceColor',c,'MarkerEdgeColor','w','LineWidth',0.6);
        if j == 1, hG(i) = hh; end
    end
end

% The energy budget E_B (about 480 fJ) is not drawn: it lies at three
% times the largest P99 and would compress the data into the left part.

ticks = cell(1,nP);
for j = 1:nP, ticks{j} = lab.(PAR{j,1}); end

set(ax,'YTick',1:nP,'YTickLabel',ticks,'TickLabelInterpreter','tex', ...
    'YDir','reverse','Layer','top','Box','on');
ylim(ax,[0.4 nP+0.6]);

pos = allVals(allVals > 0);
if cfg.paperFigs.spreadLogX && ~isempty(pos)
    set(ax,'XScale','log');
    lo = min(pos)/1.15;  hi = max(pos)*1.15;
    xlim(ax,[lo hi]);
    tk = nice_log_ticks(lo, hi);
    ax.XTick = tk;
    ax.XTickLabel = compose('%g', tk);
    ax.XMinorGrid = 'off';        % would clash with the explicit ticks
elseif ~isempty(pos)
    d = 0.06*(max(pos)-min(pos)) + eps;
    xlim(ax,[5*floor((min(pos)-d)/5) 5*ceil((max(pos)+d)/5)]);
end

xlabel(ax,'Worst-pattern compute energy E_{worst} (fJ)', ...
       'Interpreter','tex','FontSize',sty.fsLabel);
grid(ax,'on'); ax.GridAlpha = 0.22;
apply_axis_style(ax, sty);

names = cellfun(@(x) x.g.name, R, 'UniformOutput', false);
legend(ax,hG,names(:).', ...
       'Orientation','horizontal','Box','off','Location','southoutside', ...
       'FontSize',sty.fsLegend,'FontName',sty.font,'Interpreter','tex');

export_fig(fig, fullfile(cfg.outDir,'fig_gaussian_spread'), cfg);
end


%% ========================================================================
%  FIGURE 2 -- EMPIRICAL CDFs OF THE PARAMETERS THAT MATTER
%% ========================================================================
function draw_cdf_grid(R, PAR, cfg, sty)

nP  = size(PAR,1);
nG  = numel(R);
lab = tex_labels();

% Select by coefficient of variation, not by raw spread: a parameter that
% moves the energy by a few tenths of a percent is measurable but does not
% earn a panel. Its contribution belongs in one sentence of the text.
minCV = cfg.paperFigs.cdfMinCVPct;
cvMax = zeros(1,nP);
for j = 1:nP
    for i = 1:nG
        cvMax(j) = max(cvMax(j), safe(100*R{i}.stat(j).cv));
    end
end

if strcmpi(cfg.paperFigs.cdfParams,'auto') && any(cvMax >= minCV)
    sel = find(cvMax >= minCV);
else
    sel = 1:nP;
end

nS = numel(sel);
% Printed at 0.49\textwidth = 7.85 cm, next to the CV ranking.
if nS <= 2, nRow = 1; else, nRow = 2; end
figW = 7.85;
nCol = ceil(nS/nRow);
figH = 3.3*nRow + 1.0;

fig = figure('Color','w','Units','centimeters','WindowStyle','normal', ...
             'Position',[1 1 figW figH],'PaperPositionMode','auto', ...
             'Renderer','painters');
tl = tiledlayout(fig,nRow,nCol,'TileSpacing','compact','Padding','compact');

letters = 'abcdefgh';
hG = gobjects(1,nG);

for m = 1:nS

    j  = sel(m);
    ax = nexttile(tl,m); hold(ax,'on');
    degenerate = true;

    for i = 1:nG

        e = sort_finite(R{i}.Eworst(:,j)*1e15);
        if isempty(e), continue; end

        c = sty.gates(min(i,size(sty.gates,1)),:);
        s = sty.styles{min(i,numel(sty.styles))};
        w = sty.widths(min(i,numel(sty.widths)));

        if spread_is_zero(e, cfg.zeroSpreadRelTol)
            hh = plot(ax,[mean(e) mean(e)],[0 1],s,'Color',c,'LineWidth',w);
        else
            degenerate = false;
            F  = (1:numel(e))/numel(e);
            hh = stairs(ax, e, F, s, 'Color', c, 'LineWidth', w);
        end

        if m == 1, hG(i) = hh; end
    end

        if degenerate
        text(ax,0.5,0.55,'no measurable spread','Units','normalized', ...
             'HorizontalAlignment','center','FontSize',sty.fsAnnot, ...
             'FontName',sty.font,'Color',[0.35 0.35 0.35]);
    else
        % Fit the axis to the data; MATLAB's automatic limit pulls the
        % lower bound to zero and leaves the left half of the tile empty.
        lo = inf; hi = -inf;
        for i = 1:nG
            e = sort_finite(R{i}.Eworst(:,j)*1e15);
            if ~isempty(e), lo = min(lo,e(1)); hi = max(hi,e(end)); end
        end
        d = 0.06*(hi-lo);
        xlim(ax,[lo-d hi+d]);
    end

    

    title(ax, lab.(PAR{j,1}),'Interpreter','tex', ...
          'FontWeight','normal','FontSize',sty.fsTitle);

    ylim(ax,[0 1]);
    set(ax,'YTick',0:0.5:1,'Layer','top','Box','on');
    grid(ax,'on'); ax.GridAlpha = 0.22;
    apply_axis_style(ax, sty);

    if m > nS-nCol
        xlabel(ax,'E_{worst} (fJ)','Interpreter','tex', ...
               'FontSize',sty.fsLabel);
    end
    if mod(m-1,nCol) == 0
        ylabel(ax,'CDF','FontSize',sty.fsLabel);
    else
        ax.YTickLabel = [];
    end

    % (inner panel letters removed: LaTeX labels the figure halves)
end

names = cellfun(@(x) x.g.name, R, 'UniformOutput', false);
lgd = legend(hG, names,'Orientation','horizontal','Box','off', ...
             'FontSize',sty.fsLegend,'FontName',sty.font);
lgd.Layout.Tile = 'south';

export_fig(fig, fullfile(cfg.outDir,'fig_gaussian_cdf'), cfg);

dropped = setdiff(1:nP, sel);
if ~isempty(dropped)
    fprintf('\nCDF figure shows %d of %d parameters (CV >= %.2f %%).\n', ...
            nS, nP, minCV);
    fprintf('Omitted, with their largest CV over the three gates:\n');
    for j = dropped
        if cvMax(j) < cfg.paperFigs.cvFloorPct
            fprintf('    %-9s CV = 0 (does not enter the dynamics)\n', PAR{j,1});
        else
            fprintf('    %-9s CV = %.3f %%\n', PAR{j,1}, cvMax(j));
        end
    end
    fprintf('These parameters are not drawn as panels.\n');
end
end


%% ========================================================================
%  FIGURE 3 -- COEFFICIENT-OF-VARIATION RANKING
%% ========================================================================
function draw_cv_ranking(R, PAR, cfg, sty)

nP  = size(PAR,1);
nG  = numel(R);
lab = tex_labels();

Mw = zeros(nP,nG);  Mm = zeros(nP,nG);
for i = 1:nG
    for j = 1:nP
        Mw(j,i) = safe(100*R{i}.stat(j).cv);
        Mm(j,i) = safe(100*R{i}.stat(j).cvOfMean);
    end
end

fig = figure('Color','w','Units','centimeters','WindowStyle','normal', ...
             'Position',[1 1 7.85 7.6],'PaperPositionMode','auto', ...
             'Renderer','painters');
tl = tiledlayout(fig,2,1,'TileSpacing','compact','Padding','compact');

ticks = cell(1,nP);
for j = 1:nP, ticks{j} = lab.(PAR{j,1}); end

cv_panel(nexttile(tl,1), Mw, ticks, 'CV (%)','Worst-pattern energy', cfg, sty);
ax2 = nexttile(tl,2);
cv_panel(ax2, Mm, ticks, 'CV (%)','Pattern-mean energy', cfg, sty);

names = cellfun(@(x) x.g.name, R, 'UniformOutput', false);
lgd = legend(ax2, names,'Orientation','horizontal','Box','off', ...
             'FontSize',sty.fsLegend,'FontName',sty.font);
lgd.Layout.Tile = 'south';

export_fig(fig, fullfile(cfg.outDir,'fig_gaussian_ranking'), cfg);
end


function cv_panel(ax, M, ticks, ylab, letter, cfg, sty)

floorPct = cfg.paperFigs.cvFloorPct;

% A CV of order 1e-12 % is floating-point noise around an exact zero: the
% parameter never enters the dynamics. Drawing it on a log axis would add
% ten empty decades, so it is suppressed and labelled instead.
isZero = M < floorPct;
Mplot  = M;
Mplot(isZero) = NaN;

b = bar(ax, Mplot, 'grouped', 'EdgeColor','none','BarWidth',0.86);
for i = 1:numel(b)
    b(i).FaceColor = sty.gates(min(i,size(sty.gates,1)),:);
end

set(ax,'XTick',1:size(M,1),'XTickLabel',ticks, ...
    'TickLabelInterpreter','tex');
ylabel(ax, ylab, 'Interpreter','tex','FontSize',sty.fsLabel);

pos = Mplot(isfinite(Mplot) & Mplot > 0);
if ~isempty(pos)
    lo = 10^floor(log10(min(pos)));
    hi = 10^ceil(log10(max(pos)));
    if hi/lo > 50
        set(ax,'YScale','log');
        ylim(ax,[lo hi]);
        % One labelled tick per decade, written out (0.01 ... 100).
        tk = 10.^(round(log10(lo)):round(log10(hi)));
        ax.YTick = tk;
        ax.YTickLabel = compose('%g', tk);
        ax.YMinorGrid = 'off';
    else
        ylim(ax,[0 1.15*max(pos)]);
    end
end

allZero = all(isZero, 2);
yl = ylim(ax);
for j = find(allZero).'
    if strcmp(ax.YScale,'log')
        yTxt = yl(1)*(yl(2)/yl(1))^0.05;
    else
        yTxt = yl(1) + 0.05*(yl(2)-yl(1));
    end
    text(ax, j, yTxt, '0','HorizontalAlignment','center', ...
         'VerticalAlignment','bottom','FontSize',sty.fsAnnot, ...
         'FontName',sty.font,'Color',[0.35 0.35 0.35]);
end

grid(ax,'on'); ax.GridAlpha = 0.22;
set(ax,'Layer','top','Box','on');
apply_axis_style(ax, sty);

% Panel title (the halves are labelled (a) and (b) in the article).
title(ax, letter, 'FontWeight','normal','FontSize',sty.fsTitle, ...
      'FontName',sty.font);
end


%% ========================================================================
%  FIGURE 4 -- SAMPLED PARAMETER DISTRIBUTIONS (VERIFICATION)
%% ========================================================================
function draw_param_pdf(PAR, MC, cfg, sty)

nP  = size(PAR,1);
lab = tex_labels();
Z   = erf(cfg.truncSigma/sqrt(2));

fig = figure('Color','w','Units','centimeters', ...
             'Position',[1 1 17.8 10.4],'PaperPositionMode','auto', ...
             'Renderer','painters');
tl = tiledlayout(fig,2,4,'TileSpacing','compact','Padding','compact');

for j = 1:nP
    ax = nexttile(tl,j); hold(ax,'on');

    histogram(ax, MC.theta(:,j), cfg.paramBins, ...
              'Normalization','pdf','FaceAlpha',0.30, ...
              'FaceColor',[0.45 0.55 0.62],'EdgeColor','none');

    xg = linspace(MC.low(j), MC.high(j), 400);
    fg = exp(-0.5*((xg-MC.mu(j))/MC.sigma(j)).^2) ./ ...
         (MC.sigma(j)*sqrt(2*pi)*Z);
    plot(ax, xg, fg, '-', 'Color',[0.071 0.329 0.235],'LineWidth',1.8);

    title(ax, lab.(PAR{j,1}),'Interpreter','tex', ...
          'FontWeight','normal','FontSize',sty.fsTitle);
    if mod(j,4) == 1
        ylabel(ax,'Probability density','FontSize',sty.fsLabel);
    end

    set(ax,'Layer','top','Box','on');
    grid(ax,'on'); ax.GridAlpha = 0.22;
    apply_axis_style(ax, sty);
end

export_fig(fig, fullfile(cfg.outDir,'fig_gaussian_param_pdf'), cfg);
end


%% ========================================================================
%  LATEX TABLE  (the .tex file still uses LaTeX markup, as it must)
%% ========================================================================
function write_latex_table(R, PAR, MC, cfg)

fname = fullfile(cfg.outDir,'table_gaussian_summary.tex');
fid = fopen(fname,'w');
if fid < 0
    warning('paper_figs_gaussian:tex','Could not open %s', fname); return
end

lab   = latex_labels();
nP    = size(PAR,1);
bound = 3/cfg.nSamples;
fl    = cfg.paperFigs.cvFloorPct;

fprintf(fid,'%% Generated by paper_figs_gaussian.m -- do not edit by hand.\n');
fprintf(fid,'%% N = %d truncated-Gaussian samples per parameter.\n', cfg.nSamples);
fprintf(fid,['%% A CV entry of 0 means the parameter does not enter the ' ...
             'dynamics at this operating point.\n\n']);

for i = 1:numel(R)

    fprintf(fid,'%% ---- %s ----\n', R{i}.g.name);
    fprintf(fid,'\\begin{tabular}{lcccccccc}\n\\toprule\n');
    fprintf(fid,['Parameter & $\\sigma_{\\mathrm{rel}}$ & ' ...
                 '$\\widehat{\\mathbb{E}}[E_{\\mathrm{worst}}]$ & ' ...
                 '$\\widehat{\\sigma}_{E}$ & CV & ' ...
                 '$P_{50}$ & $P_{90}$ & $P_{99}$ & ' ...
                 '$P_{\\mathrm{bad}}$\\\\\n']);
    fprintf(fid,[' & & (fJ) & (fJ) & (\\%%) & (fJ) & (fJ) & (fJ) & \\\\\n' ...
                 '\\midrule\n']);

    for j = 1:nP
        s = R{i}.stat(j);
        srel = MC.sigma(j)/abs(MC.mu(j));

        cvPct = safe(100*s.cv);
        if cvPct < fl, cvStr = '0'; else, cvStr = sprintf('%.2f', cvPct); end

        if s.pBad > 0
            pbadStr = sprintf('%.2e', s.pBad);
        else
            pbadStr = sprintf('$<%.0f\\\\times10^{-4}$', bound*1e4);
        end

        fprintf(fid,'%s & %.2f & %.2f & %.3f & %s & %.2f & %.2f & %.2f & %s\\\\\n', ...
                lab.(PAR{j,1}), srel, s.mean*1e15, s.std*1e15, cvStr, ...
                s.p50*1e15, s.p90*1e15, s.p99*1e15, pbadStr);
    end

    fprintf(fid,'\\bottomrule\n\\end{tabular}\n\n');
end

fclose(fid);
fprintf('  %s\n', full_path(fname));
end


%% ========================================================================
%  CONSOLE SUMMARY
%% ========================================================================
function print_paper_numbers(R, PAR, cfg)

nP = size(PAR,1);
bound = 3/cfg.nSamples;

fprintf('\n================================================================\n');
fprintf('NUMBERS QUOTED IN THE ARTICLE\n');
fprintf('================================================================\n');

for i = 1:numel(R)

    cvs = arrayfun(@(s) safe(100*s.cv), R{i}.stat);
    [~, ord] = sort(cvs,'descend');

    fprintf('\n%s  (budget %.2f fJ)\n', R{i}.g.name, R{i}.Ebudget*1e15);

    % Which truth-table row is worst, and how often? This decides whether
    % the switching or the hold pattern governs the energy at this pulse
    % length, which is the key qualitative finding of the study.
    win = zeros(1, size(R{i}.g.pats,1));
    for j = 1:nP
        E = squeeze(R{i}.Epat(:,j,:));
        good = all(isfinite(E),2);
        if any(good)
            [~, w] = max(E(good,:), [], 2);
            win = win + accumarray(w, 1, [numel(win) 1]).';
        end
    end
    [~, wBest] = max(win);
    fprintf('  governing pattern: %s  (%.1f %% of functional samples)\n', ...
            sprintf('%d', R{i}.g.pats(wBest,:)), ...
            100*win(wBest)/max(sum(win),1));

    fprintf('  parameters ranked by CV of E_worst:\n');
    for k = 1:min(nP,4)
        j = ord(k);
        if cvs(j) < cfg.paperFigs.cvFloorPct, break; end
        fprintf(['    %d. %-9s CV = %7.3f %%   mean = %8.2f fJ   ' ...
                 'P99 = %8.2f fJ   P99/mean = %.3f\n'], ...
                k, PAR{j,1}, cvs(j), R{i}.stat(j).mean*1e15, ...
                R{i}.stat(j).p99*1e15, R{i}.stat(j).p99/R{i}.stat(j).mean);
    end

    zero = find(cvs < cfg.paperFigs.cvFloorPct);
    if ~isempty(zero)
        fprintf('  identically zero CV: %s\n', strjoin(PAR(zero,1)', ', '));
    end

    nEvents = sum(arrayfun(@(s) s.nFail + s.nExceed, R{i}.stat));
    if nEvents == 0
        fprintf(['  no failure and no budget exceedance in any sweep;\n' ...
                 '  report the rule-of-three bound %.1e, not zero.\n'], bound);
    else
        fprintf('  %d failure/exceedance events observed.\n', nEvents);
    end
end

fprintf('================================================================\n');
end


%% ========================================================================
%  HELPERS
%% ========================================================================
function [R, PAR, MC, cfg] = locate_results()

try
    R   = evalin('base','R');
    PAR = evalin('base','PAR');
    MC  = evalin('base','MC');
    cfg = evalin('base','cfg');
    return
catch
end

cand = fullfile('gaussian_compute_energy_results','gaussian_mc_results.mat');
if exist(cand,'file')
    S = load(cand);
    R = S.R; PAR = S.PAR; MC = S.MC; cfg = S.cfg;
    fprintf('Loaded Monte Carlo results from %s\n', cand);
    return
end

error(['Monte Carlo results not found. Run the main script first, then ' ...
       'call paper_figs_gaussian(R, PAR, MC, cfg).']);
end


function cfg = fill_defaults(cfg)
if ~isfield(cfg,'outDir'),           cfg.outDir = 'gaussian_compute_energy_results'; end
if ~isfield(cfg,'zeroSpreadRelTol'), cfg.zeroSpreadRelTol = 1e-6; end
if ~isfield(cfg,'paramBins'),        cfg.paramBins  = 40;    end
if ~isfield(cfg,'truncSigma'),       cfg.truncSigma = 3;     end
if ~isfield(cfg,'nSamples'),         cfg.nSamples   = 10000; end
if ~isfield(cfg,'paperFigs'),        cfg.paperFigs  = struct(); end

d = {'spreadPlot',true; 'cdfGrid',true; 'cvRanking',true; ...
     'paramPdf',false;  'latexTable',true; ...
     'cvFloorPct',1e-2; 'cdfMinCVPct',1;   'spreadLogX',true; ...
     'cdfParams','auto'; ...
     'fontSize',9;      'titleSize',10;    'savePng',false};
for k = 1:size(d,1)
    if ~isfield(cfg.paperFigs, d{k,1})
        cfg.paperFigs.(d{k,1}) = d{k,2};
    end
end
end


function sty = style_defs(cfg)
sty.font     = 'Helvetica';
sty.fs       = cfg.paperFigs.fontSize;          % 7 pt ticks at print size
sty.fsTitle  = cfg.paperFigs.titleSize;         % 8 pt
sty.fsLabel  = cfg.paperFigs.fontSize + 1;      % 8 pt
sty.fsLegend = cfg.paperFigs.fontSize + 0.5;
sty.fsAnnot  = cfg.paperFigs.fontSize;
sty.gates    = [0.071 0.329 0.235;      % NOT
                0.847 0.373 0.157;      % NOR2
                0.216 0.404 0.639];     % NOR3
sty.styles   = {'-','--',':'};
sty.widths   = [1.3 1.3 1.3];
end


function apply_axis_style(ax, sty)
ax.FontName   = sty.font;
ax.FontSize   = sty.fs;
ax.LineWidth  = 0.85;
ax.TickDir    = 'out';
ax.TickLength = [0.012 0.012];
end


function tk = nice_log_ticks(lo, hi)
% 1-2-3-5 style ticks over the actual range, so a log axis spanning less
% than a decade still carries labels.
base = [1 1.5 2 3 4 5 6 8];
e0 = floor(log10(lo));  e1 = ceil(log10(hi));
tk = [];
for e = e0:e1
    tk = [tk, base*10^e]; %#ok<AGROW>
end
tk = unique(tk(tk >= lo & tk <= hi));
if numel(tk) < 3
    tk = unique([lo, sqrt(lo*hi), hi]);
end
end


function L = tex_labels()
% TeX markup: MATLAB embeds these with a usable font, unlike the LaTeX
% interpreter, whose Greek glyphs are not copyable in the exported PDF.
L.Ron      = 'R_{ON}';
L.Roff     = 'R_{OFF}';
L.von      = 'V_{ON}';
L.voff     = 'V_{OFF}';
L.kon      = 'k_{ON}';
L.koff     = 'k_{OFF}';
L.alphaon  = '\alpha_{ON}';    % TeX markup: char(945) printed as '#'
L.alphaoff = '\alpha_{OFF}';   % in the exported PDF
end


function L = latex_labels()
% Used only for the emitted .tex table, where real LaTeX is required.
L.Ron      = '$R_{\mathrm{ON}}$';
L.Roff     = '$R_{\mathrm{OFF}}$';
L.von      = '$V_{\mathrm{ON}}$';
L.voff     = '$V_{\mathrm{OFF}}$';
L.kon      = '$k_{\mathrm{ON}}$';
L.koff     = '$k_{\mathrm{OFF}}$';
L.alphaon  = '$\alpha_{\mathrm{ON}}$';
L.alphaoff = '$\alpha_{\mathrm{OFF}}$';
end

function e = sort_finite(e)
e = sort(e(isfinite(e)));
end

function v = pct(x, q)
x = sort(x(:));
if isempty(x), v = NaN; return; end
idx = max(1, min(numel(x), ceil((q/100)*numel(x))));
v = x(idx);
end

function tf = spread_is_zero(e, relTol)
e = e(isfinite(e));
if numel(e) <= 1, tf = true; return; end
tf = (max(e)-min(e)) <= relTol*max(abs(mean(e)),1);
end

function v = safe(x)
if isfinite(x), v = x; else, v = 0; end
end

function p = full_path(f)
try
    d = dir(f);
    p = fullfile(d.folder, d.name);
catch
    p = f;
end
end

function export_fig(fig, base, cfg)
% Vector PDF is the deliverable; the PNG is only a preview and is off by
% default because raster compression degrades thin lines in line art.
pdfName = [base '.pdf'];
exportgraphics(fig, pdfName, 'ContentType','vector', ...
               'BackgroundColor','white');
fprintf('  %s\n', full_path(pdfName));

if cfg.paperFigs.savePng
    pngName = [base '.png'];
    exportgraphics(fig, pngName, 'Resolution',600,'BackgroundColor','white');
    fprintf('  %s\n', full_path(pngName));
end
end