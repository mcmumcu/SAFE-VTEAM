% replot_full_adder_summary.m
% Redraws the three-panel full-adder summary (Fig. 10 of the article)
% from the per-vector CSV written by full_adder_joint_corner_analysis_final.m,
% without re-running the simulation. Only the axis label of panel (b) differs
% from the original plotting code: the margin is a percentage of the
% applicable write or retention band, not of the resistance range.
%
% Usage: replot_full_adder_summary            % tag 'fine_relband'
%        replot_full_adder_summary('base_relband')
function replot_full_adder_summary(tag)
if nargin < 1, tag = 'fine_relband'; end
fCsv = sprintf('full_adder_vectors_%s.csv', tag);

% Parse the CSV directly: str2double always uses '.' as the decimal
% separator, so the result does not depend on the Windows locale or on how
% readtable/readcell guess the column names and types.
L   = splitlines(strtrim(string(fileread(fCsv))));
hdr = lower(regexprep(split(L(1), ','), '[^A-Za-z0-9]', ''));
D   = split(L(2:end), ',');                 % rows x columns, all text
col = @(name) find(hdr == lower(regexprep(string(name), '[^A-Za-z0-9]', '')), 1);
num = @(name) str2double(D(:, col(name)));

lbl = pad(strtrim(D(:, col('ABCin'))), 3, 'left', '0');
cats = categorical(lbl, lbl);           % keep the file order 000 ... 111

worstE   = num('WorstComputeEnergy_fJ');
margin   = num('MinLogicMargin_pctOfBand');
correct  = num('CorrectCorners');
total    = num('TotalCorners');
nCorners = total(1);

figSummary = figure('Position',[80 80 1350 420]);
tl = tiledlayout(1,3,'TileSpacing','compact','Padding','compact');

nexttile;
bar(cats, worstE);
grid on; xlabel('(A,B,C_{in})'); ylabel('Worst compute energy (fJ)');
title('257-corner worst compute energy');

nexttile;
bar(cats, margin);
grid on; xlabel('(A,B,C_{in})'); ylabel('Minimum margin (% of applicable band)');
title('Minimum write/retention margin');

nexttile;
bar(cats, correct); hold on; yline(nCorners,'--');
grid on; ylim([0 nCorners*1.05]); xlabel('(A,B,C_{in})'); ylabel('Valid corners');
title('Full-adder corner coverage');

title(tl,'Tolerance-aware MAGIC full adder');
fPdf = sprintf('full_adder_summary_%s.pdf', tag);
exportgraphics(figSummary, fPdf, 'ContentType','vector', 'BackgroundColor','white');
fprintf('Saved %s\n', fPdf);
end
