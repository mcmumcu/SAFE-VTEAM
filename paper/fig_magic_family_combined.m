function fig = fig_magic_family_combined(notFile,nor2File,nor3File,outDir)
% FIG_MAGIC_FAMILY_COMBINED  Plot saved NOT/NOR2/NOR3 family sweeps.
% No simulation, interpolation, smoothing, or modification of saved results.
%
% Run with no arguments to use the 'comparison','full' sweeps
% (output band 0.1 %, retention band 1 %), i.e. the MAT files written by
%   fig_not_tolerance_summary('comparison','full')
%   fig_nor_tolerance_summary('comparison','full')
%   fig_nor3_tolerance_summary('comparison','full')
% Missing files are selected with a dialog, in NOT/NOR2/NOR3 order.
% Or supply the three full MAT paths explicitly:
% fig_magic_family_combined('not.mat','nor2.mat','nor3.mat','paper_figs_combined')
%
% Expected format: res (4 families), cfg, p, fam, as saved by the supplied
% fig_not_tolerance_summary and fig_nor*_tolerance_summary scripts.
% Time fields are already in ps; energy fields are already in fJ.
% Point-only results and incompatible result schemas are rejected.
% Requires MATLAB with exportgraphics. The original three .m files are
% NOT required when the saved MAT files are available.
% Default inputs are the sweeps in paper_figs_not, paper_figs_nor2 and
% paper_figs_nor3 (bands referenced to the target endpoint, operands at the
% edge of the write band). The three files must share bandRef and
% operandState; files without these fields are read as 'span', 'ideal'.

if nargin<1, notFile=fullfile('paper_figs_not','comparison','full','fig_not_tolerance_data.mat'); end
if nargin<2, nor2File=fullfile('paper_figs_nor2','comparison','full','fig_nor_tolerance_data.mat'); end
if nargin<3, nor3File=fullfile('paper_figs_nor3','comparison','full','fig_nor3_tolerance_data.mat'); end
if nargin<4, outDir='paper_figs_combined'; end
files={notFile,nor2File,nor3File};
gates={'MAGIC NOT','MAGIC NOR2','MAGIC NOR3'};
D=cell(1,3);
for g=1:3
    if ~isfile(files{g})
        [name,path]=uigetfile('*.mat',['Select saved full sweep: ' gates{g}]);
        if isequal(name,0), error('Selection cancelled for %s.',gates{g}); end
        files{g}=fullfile(path,name);
    end
    D{g}=load(files{g},'res','cfg','p','fam');
    if ~isfield(D{g}.cfg,'bandRef'), D{g}.cfg.bandRef='span'; end
    if ~isfield(D{g}.cfg,'operandState'), D{g}.cfg.operandState='ideal'; end
    validate_data(D{g},g,gates{g});
    fprintf('%s: %s\n',gates{g},files{g});
    fprintf('  dtMax = %.4g ps; output = %.4g%%; retention = %.4g%%; bands: %s; operands: %s\n', ...
        D{g}.cfg.dtMax*1e12,100*D{g}.cfg.logicFrac,100*D{g}.cfg.holdFrac, ...
        D{g}.cfg.bandRef,D{g}.cfg.operandState);
    if abs(D{g}.cfg.logicFrac-1e-3)>eps || abs(D{g}.cfg.holdFrac-1e-2)>eps
        warning(['%s: bands are %.4g%% / %.4g%%, not the paper''s design ' ...
            'bands 0.1%% / 1%%. Use the ''comparison'' mode sweeps.'], ...
            gates{g},100*D{g}.cfg.logicFrac,100*D{g}.cfg.holdFrac);
    end
end
fields={'V0','Tmax','logicFrac','holdFrac','cornerMode','dtMax', ...
        'dtMin','fracAbs','fracRel','Rsw','bandRef','operandState'};
for g=2:3
    for j=1:numel(fields)
        key=fields{j};
        assert(isequaln(D{1}.cfg.(key),D{g}.cfg.(key)), ...
            'Incompatible %s between NOT and %s. Select matching sweeps.',key,gates{g});
    end
    assert(isequaln(D{1}.p,D{g}.p),'Nominal device profiles differ.');
    assert(isequaln({D{1}.res.name},{D{g}.res.name}),'Family order differs.');
end

% Normalize only field names, preserving all numerical values and NaNs.
P=cell(3,4); allT=[]; allE=[];
for g=1:3
    for j=1:4
        r=D{g}.res(j);
        if g==1
            r.Tk=r.Tw; r.Ek=[r.E0w;r.E1w]; r.En=r.E1n;
        end
        P{g,j}=r;
        allT=[allT r.Tk(:).' r.Tn(:).']; %#ok<AGROW>
        allE=[allE r.Ek(:).' r.En(:).']; %#ok<AGROW>
    end
end
ylimits={log_limits(allT),log_limits(allE)};
V=D{1}.cfg.V0(:).'; xl=[V(1) V(end)];
% Consistent colors/line styles indexed by number of logic-1 inputs k=0:3.
cols=[0.80 0.32 0.08; 0.02 0.36 0.25; 0.10 0.37 0.70; 0.52 0.25 0.61];
styles={'-.','-','--',':'};
fig=figure('Color','w','Units','centimeters','Position',[1 1 18 21], ...
    'Renderer','painters','PaperPositionMode','auto', ...
    'Name','Paired-family MAGIC analysis','NumberTitle','off');
% Fixed axes positions reserve space explicitly for labels and the legend.
left=0.10; right=0.018; gap=0.026; aw=(1-left-right-3*gap)/4;
ah=0.105; blockTop=[0.900 0.622 0.344]; rowGap=0.020;
familyTitles={'R_{ON} - R_{OFF}','V_{ON} - V_{OFF}', ...
              'k_{ON} - k_{OFF}','\alpha_{ON} - \alpha_{OFF}'};
letters='abc'; axesList=gobjects(6,4);
for j=1:4
    annotation(fig,'textbox',[left+(j-1)*(aw+gap) 0.950 aw 0.027], ...
        'String',familyTitles{j},'Interpreter','tex', ...
        'HorizontalAlignment','center','EdgeColor','none','Margin',0, ...
        'FontName','Times New Roman','FontSize',10);
end
for g=1:3
    annotation(fig,'textbox',[left blockTop(g)+0.004 0.8 0.026], ...
        'String',sprintf('(%s) %s',letters(g),gates{g}), ...
        'EdgeColor','none','FontName','Times New Roman', ...
        'FontSize',11,'FontWeight','bold','Margin',0);
    for row=1:2
        yl=ylimits{row}; y=blockTop(g)-row*ah-(row-1)*rowGap;
        for j=1:4
            ax=axes('Parent',fig,'Units','normalized', ...
                'Position',[left+(j-1)*(aw+gap) y aw ah]);
            axesList((g-1)*2+row,j)=ax;
            hold(ax,'on');
            set(ax,'YScale','log','XLim',xl,'YLim',yl,'Box','on', ...
                'FontName','Times New Roman','FontSize',9.5, ...
                'LineWidth',0.65,'TickDir','out','Layer','top', ...
                'XTick',[0.8 1.2 1.6 1.9],'YMinorTick','off', ...
                'XGrid','off','YGrid','on','YMinorGrid','off','GridAlpha',0.13);
            r=P{g,j};
            shade_regions(ax,V,r.fail,yl);
            for k=g:-1:0
                if row==1
                    if k==0, continue; end
                    curve=r.Tk(k,:);
                else
                    curve=r.Ek(k+1,:);
                end
                plot(ax,V,curve,'Color',cols(k+1,:),'LineStyle',styles{k+1}, ...
                    'LineWidth',1.35);
            end
            if row==1, nominal=r.Tn; else, nominal=r.En; end
            plot(ax,V,nominal,'Color',[0.32 0.32 0.32], ...
                'LineStyle','--','LineWidth',0.9);
            if j==1
                if row==1, ylabel(ax,'Time (ps)'); else, ylabel(ax,'Energy (fJ)'); end
            else
                set(ax,'YTickLabel',[]);
            end
            if g==3 && row==2
                xlabel(ax,'V_0 (V)');
            else
                set(ax,'XTickLabel',[]);
            end
        end
    end
end
% A single legend; k=0 is present in the energy rows only.
la=axes('Parent',fig,'Position',[left 0.015 0.88 0.04],'Visible','off');
hold(la,'on'); h=gobjects(1,5);
for k=0:3
    h(k+1)=plot(la,nan,nan,'Color',cols(k+1,:), ...
        'LineStyle',styles{k+1},'LineWidth',1.35);
end
h(5)=plot(la,nan,nan,'--','Color',[0.32 0.32 0.32],'LineWidth',0.9);
lg=legend(la,h,{'k = 0 (hold)','k = 1','k = 2','k = 3','Nominal'}, ...
    'Orientation','horizontal','NumColumns',5,'Box','off', ...
    'FontName','Times New Roman','FontSize',9);
set(lg,'Units','normalized','Position',[0.08 0.038 0.90 0.023]);
annotation(fig,'textbox',[0.06 0.010 0.93 0.020], ...
    'String','Grey: switching timeout     / hatching: state-validity failure', ...
    'HorizontalAlignment','center','EdgeColor','none','Margin',0, ...
    'FontName','Times New Roman','FontSize',9);
drawnow;
if ~exist(outDir,'dir'), mkdir(outDir); end
base=fullfile(outDir,'fig_magic_family_combined');
exportgraphics(fig,[base '.pdf'],'ContentType','vector','BackgroundColor','white');
exportgraphics(fig,[base '.png'],'Resolution',600,'BackgroundColor','white');
savefig(fig,[base '.fig']);
write_tex([base '.tex'],D{1}.cfg);
fprintf('\nSaved PDF, PNG, editable FIG and LaTeX block:\n%s\n',base);
end

function validate_data(d,n,name)
assert(all(isfield(d,{'res','cfg','p','fam'})), ...
    '%s: expected res, cfg, p and fam from a saved full sweep.',name);
assert(numel(d.res)==4,'%s: expected four parameter families.',name);
assert(all(isfield(d.cfg,{'V0','Tmax','logicFrac','holdFrac','cornerMode', ...
    'dtMax','dtMin','fracAbs','fracRel','Rsw'})), ...
    '%s: incompatible configuration schema.',name);
V=d.cfg.V0;
assert(isvector(V) && numel(V)>2 && all(isfinite(V)) && all(diff(V)>0), ...
    '%s: a full increasing voltage sweep is required, not point-mode data.',name);
if n>1
    assert(isfield(d.cfg,'fanIn') && d.cfg.fanIn==n, ...
        '%s: wrong fan-in in saved file.',name);
end
for j=1:4
    r=d.res(j); required={'name','Tw','Tn','fail','nCorner'};
    if n==1, required=[required {'E0w','E1w','E1n'}];
    else, required=[required {'Tk','Ek','En'}]; end
    assert(all(isfield(r,required)),'%s: incompatible result fields.',name);
    vectors={'Tw','Tn','fail'};
    if n==1, vectors=[vectors {'E0w','E1w','E1n'}];
    else, vectors=[vectors {'En'}]; end
    for q=1:numel(vectors)
        assert(isequal(size(r.(vectors{q})),[1 numel(V)]), ...
            '%s: unexpected shape for %s.',name,vectors{q});
    end
    if n>1
        assert(isequal(size(r.Tk),[n numel(V)]) && ...
               isequal(size(r.Ek),[n+1 numel(V)]),'Invalid pattern dimensions.');
    end
    % Codes: 0 valid, 1 timeout, 2 input retention, 3 output hold,
    % 4 switching output invalid at pulse end. Codes 2-4 are all
    % state-validity failures and are hatched together.
    assert(all(ismember(r.fail,0:4)), ...
        '%s: unknown failure code in saved results.',name);
    assert(r.nCorner==9,'This figure/caption expects nine corners per family.');
end
end

function lim=log_limits(values)
v=values(isfinite(values) & values>0);
assert(~isempty(v),'No positive valid data to plot.');
lim=10.^[floor(log10(min(v))) ceil(log10(max(v)))];
if lim(1)==lim(2), lim=lim.*[0.1 10]; end
end

function shade_regions(ax,V,fail,yl)
edges=[V(1) (V(1:end-1)+V(2:end))/2 V(end)];
for code=1:2
    if code==1, mask=(fail==1); else, mask=(fail>=2); end
    starts=find(diff([false mask])==1);
    stops=find(diff([mask false])==-1);
    for j=1:numel(starts)
        a=edges(starts(j)); b=edges(stops(j)+1);
        if code==1, color=[0.88 0.88 0.88]; else, color=[0.97 0.97 0.97]; end
        patch(ax,[a b b a],[yl(1) yl(1) yl(2) yl(2)],color, ...
            'EdgeColor','none','HandleVisibility','off');
        if code==2
            % Diagonals in axes-normalized coordinates, valid on a log y axis.
            ua=(a-V(1))/(V(end)-V(1)); ub=(b-V(1))/(V(end)-V(1));
            for c=-1:0.18:1
                u1=max(ua,-c); u2=min(ub,1-c);
                if u2<=u1, continue; end
                u=[u1 u2]; v=u+c;
                plot(ax,V(1)+u*(V(end)-V(1)), ...
                    10.^(log10(yl(1))+v*log10(yl(2)/yl(1))), ...
                    'Color',[0.72 0.72 0.72],'LineWidth',0.45, ...
                    'HandleVisibility','off');
            end
        end
    end
end
end

function write_tex(path,cfg)
fid=fopen(path,'w');
if fid<0, error('Cannot write %s.',path); end
cleanup=onCleanup(@() fclose(fid)); %#ok<NASGU>
lines={ ...
'\begin{figure*}[p]', ...
'\centering', ...
'\includegraphics[width=\textwidth]{fig_magic_family_combined.pdf}', ...
['\caption{Paired-family tolerance analysis of (a) NOT, (b) NOR2 and ' ...
 '(c) NOR3 with a $' num2str(cfg.Tmax*1e9) '\,\mathrm{ns}$ compute budget, ' ...
 'a $' num2str(cfg.logicFrac*100) '\,\%$ output band and a $' ...
 num2str(cfg.holdFrac*100) '\,\%$ retention band' bandText(cfg) '. '], ...
'Columns denote parameter families; each gate occupies a timing row and an energy row.', ...
'Here $k$ is the number of logic-1 inputs. Timing curves show per-pattern', ...
'corner maxima; their envelope defines the common pulse at each voltage.', ...
'Energy curves are the per-pattern corner maxima evaluated at that pulse.', ...
'Nominal curves use the nominal pulse (NOT energy: switching pattern;', ...
'NOR energy: maximum over patterns). Grey shading marks switching timeout;', ...
'hatching marks state-validity failures. Each family contains nine corners.}', ...
'\label{fig:magic_family}', ...
'\end{figure*}'};
for i=1:numel(lines), fprintf(fid,'%s\n',lines{i}); end
end

function s=bandText(cfg)
% Caption wording for the band reference and the operand start state.
if strcmp(cfg.bandRef,'endpoint')
    s=' referenced to the target endpoint';
else
    s=' referenced to the span $R_{\mathrm{OFF}}-R_{\mathrm{ON}}$';
end
if strcmp(cfg.operandState,'bandEdge')
    s=[s ', with operands starting at the edge of the write band'];
end
end
