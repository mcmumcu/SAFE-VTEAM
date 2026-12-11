%% fig_matlab_workflow.m
% Four-stage workflow figure: SAFE-VTEAM per-voltage common-pulse analysis
% for MAGIC NOT / NOR2 / NOR3 gates.
%
% Output : fig_matlab_workflow.pdf  (vector, IEEE double column, 7.16 x 2.95 in)
% Requires: MATLAB R2020a or newer (exportgraphics)
%
% All geometry is in inches and the axes use a 1:1 aspect ratio, so the font
% sizes below are the final printed sizes when the PDF is included with
% \includegraphics[width=\textwidth]{fig_matlab_workflow.pdf}.

clear; close all;

%% ===================== User options =====================
showStepNumbers = false;   % true -> prefix box titles with 1..12 (for "Step n" references)
outFile         = 'fig_matlab_workflow.pdf';
fontName        = 'Times New Roman';   % matches IEEE body text

%% ===================== Layout (inches) =====================
W   = 7.16;  H = 2.95;               % figure size
mL  = 0.03;  pw = 1.66; gap = 0.16;  % left margin, panel width, gap between panels
pB  = 0.40;                          % panel bottom
pT  = 2.62;  hH = 0.27;              % header bottom edge, header height
bh  = 0.56;  bm = 0.07;              % box height, box side margin in panel
bTops  = [2.55 1.79 1.03];           % top edge of the three boxes
dTitle = 0.140;                      % title -> first detail line
dLine  = 0.125;                      % detail line spacing
fsH = 8.6;  fsT = 8.2;  fsD = 7.6;   % header / box title / detail font size (pt)
yLoop = 0.17;                        % y of the feedback-loop line

%% ===================== Colours =====================
acc = [0.17 0.33 0.52;   % 1  slate blue
       0.20 0.42 0.52;   % 2  steel teal
       0.18 0.47 0.40;   % 3  green-teal
       0.38 0.31 0.48];  % 4  muted purple
tint   = @(c,a) 1 - (1 - c)*a;       % a = 1 -> full colour, a -> 0 -> white
cText  = [0.15 0.15 0.15];
cPanel = [0.965 0.97 0.975];
cPEdge = [0.80 0.82 0.85];
cBEdge = [0.78 0.80 0.84];
cFlow  = [0.42 0.46 0.52];

%% ===================== Content (TeX interpreter) =====================
stages = {'Model & setup', 'Pulse extraction', 'Validity & energy', 'Operating point'};

% B{i,j} = {title, {line 1, line 2}, isOutput}
B = cell(4,3);
B{1,1} = {'VTEAM model', ...
          {'Nominal parameters \bf\theta\rm_{nom}', ...
           'ON: \pm15 %   |   OFF: \pm30 %'}, false};
B{1,2} = {'Programming', ...
          {'Characterize SET / RESET', ...
           'Preset output to {\itR}_{ON}'}, false};
B{1,3} = {'Gate configuration', ...
          {'NOT, NOR2 and NOR3', ...
           'All input patterns'}, true};

B{2,1} = {'Voltage & corner sets', ...
          {'Sampled voltage grid {\itV}_0', ...
           'Family / joint corner sets'}, false};
B{2,2} = {'Switching times', ...
          {'Find {\itT}_{{\itp},{\itc}}({\itV}_0)', ...
           'for each switching pattern'}, false};
B{2,3} = {'Common pulse', ...
          {'{\itT}^*({\itV}_0) = max_{{\itp},{\itc}} {\itT}_{{\itp},{\itc}}({\itV}_0)', ...
           'Reject switching timeouts'}, true};

B{3,1} = {'Common-pulse replay', ...
          {'Apply {\itT}^*({\itV}_0) to every case', ...
           'Output & retention checks'}, false};
B{3,2} = {'Compute energy', ...
          {'Integrate device power', ...
           'over the full common pulse'}, false};
B{3,3} = {'Robust voltage set', ...
          {'Valid voltages and {\itE}^*({\itV}_0)', ...
           'across all evaluated cases'}, true};

B{4,1} = {'Voltage selection', ...
          {'Use the joint-corner window', ...
           'Apply a voltage guard band'}, false};
B{4,2} = {'Statistical verification', ...
          {'Truncated-Gaussian draws', ...
           'Yield and energy statistics'}, false};
B{4,3} = {'Verified design point', ...
          {'{\itV}^*, {\itT}^* and {\itE}^*', ...
           'Voltage, pulse and energy'}, true};

loopLabel = 'Repeat for each sampled voltage {\itV}_0';

%% ===================== Figure / axes =====================
fig = figure('Units','inches','Position',[1 1 W H],'Color','w', ...
             'PaperUnits','inches','PaperSize',[W H],'PaperPosition',[0 0 W H], ...
             'Renderer','painters');
ax = axes('Parent',fig,'Units','normalized','Position',[0 0 1 1]);
hold(ax,'on'); axis(ax,'off');
set(ax,'XLim',[0 W],'YLim',[0 H],'DataAspectRatio',[1 1 1]);

T = @(x,y,s,fs,col,wt,ha) text(ax,x,y,s,'HorizontalAlignment',ha, ...
        'VerticalAlignment','middle','FontName',fontName,'FontSize',fs, ...
        'Color',col,'FontWeight',wt,'Interpreter','tex');

%% ===================== Panels and boxes =====================
step = 0;
for i = 1:4
    x = mL + (i-1)*(pw + gap);
    c = acc(i,:);

    % panel body
    rrect(ax, x, pB, pw, pT + hH - pB, 0.05, cPanel, cPEdge, 0.6);

    % header: rounded top, square bottom
    rrect(ax, x, pT, pw, hH, 0.05, c, c, 0.6);
    rectangle(ax,'Position',[x pT pw 0.06],'FaceColor',c,'EdgeColor','none');

    % stage number badge + stage title
    r  = 0.085; cx = x + 0.17; cy = pT + hH/2;
    rectangle(ax,'Position',[cx-r cy-r 2*r 2*r],'Curvature',[1 1], ...
              'FaceColor',[1 1 1],'EdgeColor','none');
    T(cx, cy, sprintf('\\bf%d', i), fsH-0.6, c, 'bold', 'center');
    T(x + 0.17 + (pw - 0.17)/2, cy, ['\bf' stages{i}], fsH, [1 1 1], 'bold', 'center');

    for j = 1:3
        step = step + 1;
        ttl = B{i,j}{1}; d = B{i,j}{2}; isOut = B{i,j}{3};
        if showStepNumbers, ttl = sprintf('%d. %s', step, ttl); end

        bx = x + bm;  bw = pw - 2*bm;  by = bTops(j) - bh;
        if isOut
            rrect(ax, bx, by, bw, bh, 0.035, tint(c,0.10), c, 1.1);
        else
            rrect(ax, bx, by, bw, bh, 0.035, [1 1 1], cBEdge, 0.6);
        end

        % vertically centred text block: title + detail lines
        blockH = dTitle + (numel(d)-1)*dLine;
        yT = by + bh/2 + blockH/2;
        T(bx + bw/2, yT, ['\bf' ttl], fsT, c, 'bold', 'center');
        for k = 1:numel(d)
            T(bx + bw/2, yT - dTitle - (k-1)*dLine, d{k}, fsD, cText, 'normal', 'center');
        end

        if j < 3
            arrow(ax, [bx+bw/2 by-0.012], [bx+bw/2 bTops(j+1)+0.012], cFlow, '-');
        end
    end

    % stage-to-stage arrow between headers
    if i < 4
        arrow(ax, [x+pw+0.025 pT+hH/2], [x+pw+gap-0.025 pT+hH/2], cFlow, '-');
    end
end

%% ===================== Feedback loop: stage 3 -> stage 2 =====================
x2 = mL + 1*(pw+gap) + pw/2;
x3 = mL + 2*(pw+gap) + pw/2;
plot(ax, [x3 x3 x2], [pB-0.01 yLoop yLoop], '--', 'Color', cFlow, 'LineWidth', 0.8);
arrow(ax, [x2 yLoop], [x2 pB-0.01], cFlow, '--');
text(ax, (x2+x3)/2, yLoop, loopLabel, ...
     'HorizontalAlignment','center','VerticalAlignment','middle', ...
     'FontName',fontName,'FontSize',fsD,'Color',[0.30 0.33 0.38], ...
     'BackgroundColor','w','Margin',1,'Interpreter','tex');

%% ===================== Export =====================
exportgraphics(fig, outFile, 'ContentType', 'vector', 'BackgroundColor', 'white');
fprintf('Saved %s\n', outFile);

%% ===================== Helpers =====================
function rrect(ax, x, y, w, h, r, fc, ec, lw)
% Rounded rectangle, corner radius r in inches (axes are 1:1).
    cv = min([2*r/w, 2*r/h; 1 1]);
    rectangle(ax,'Position',[x y w h],'Curvature',cv, ...
              'FaceColor',fc,'EdgeColor',ec,'LineWidth',lw);
end

function arrow(ax, p0, p1, col, ls)
% Straight arrow with a filled triangular head (sizes in inches).
    L = 0.060; Wd = 0.030;
    v = (p1 - p0) / norm(p1 - p0);  n = [-v(2) v(1)];
    base = p1 - L*v;
    plot(ax, [p0(1) base(1)], [p0(2) base(2)], ls, 'Color', col, 'LineWidth', 0.8);
    tri = [p1; base + Wd*n; base - Wd*n];
    patch(ax, tri(:,1), tri(:,2), col, 'EdgeColor', 'none');
end