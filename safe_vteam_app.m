function varargout = safe_vteam_app()
%SAFE_VTEAM_APP  Graphical interface of SAFE-VTEAM.
%
%   safe_vteam_app opens a window in which you enter the VTEAM parameters
%   of a device, the parameter tolerances and the analysis options, run
%   the joint-corner analysis of safe_vteam, and inspect the result:
%   the safe voltage window of each MAGIC gate, the common window, the
%   operating voltage, the converged operating pulse T_op, the worst-case
%   energy, the pulse and energy over the voltage grid, and the reason
%   for every rejected voltage.
%
%   The window only collects the inputs and calls
%       res = safe_vteam(device, 'Name', Value, ...)
%   so every result is identical to a call of the function from the
%   command line. The command that reproduces a run is written to the
%   Log tab.
%
%   Results can be saved as a .mat file (the struct res of safe_vteam),
%   loaded again, and exported as a PDF figure and CSV tables.
%
%   Requires MATLAB R2020b or later. The Parallel Computing Toolbox is
%   optional.
%
%   See also SAFE_VTEAM.

here = fileparts(mfilename('fullpath'));
if isempty(which('safe_vteam')), addpath(here); end

% ------------------------------------------------------------ constants
PAR = { ...  % name, reference value, unit, meaning
    'Ron',      1e3,    'ohm', 'low resistance, logic 1'
    'Roff',     300e3,  'ohm', 'high resistance, logic 0'
    'von',      1.5,    'V',   'SET threshold, > 0'
    'voff',     -0.3,   'V',   'RESET threshold, < 0'
    'kon',      -216.2, 'm/s', 'SET rate constant, < 0'
    'koff',     0.091,  'm/s', 'RESET rate constant, > 0'
    'alphaon',  4,      '-',   'SET exponent'
    'alphaoff', 4,      '-',   'RESET exponent'
    'won',      0,      'm',   'lower state boundary'
    'woff',     3e-9,   'm',   'upper state boundary'
    'pwin',     10,     '-',   'window-function exponent'
    'deltav',   0.1,    'V',   'threshold smoothing width' };
TOLPAR = {'Ron';'Roff';'von';'voff';'kon';'koff';'alphaon';'alphaoff'};
ONSIDE = {'Ron','von','kon','alphaon'};
GATENAME = {'NOT','NOR2','NOR3'};

res = [];          % result of the last run or of a loaded file
lastLog = '';

% ------------------------------------------------------------ window
fig = uifigure('Name', 'SAFE-VTEAM', 'Position', [60 50 1240 780]);
main = uigridlayout(fig, [2 2]);
main.ColumnWidth = {430, '1x'};
main.RowHeight = {'1x', 22};
main.Padding = [8 6 8 6];

% ============================================================ LEFT: inputs
left = uigridlayout(main, [2 1]);
left.Layout.Row = 1;  left.Layout.Column = 1;
left.RowHeight = {'1x', 40};
left.Padding = [0 0 0 0];
tgIn = uitabgroup(left);
tgIn.Layout.Row = 1;

% ---- Device tab -----------------------------------------------------------
tDev = uitab(tgIn, 'Title', 'Device');
gDev = uigridlayout(tDev, [3 1]);
gDev.RowHeight = {'1x', 30, 52};
hDev = uitable(gDev, 'Data', deviceTable(cell2mat(PAR(:,2))), ...
    'ColumnName', {'Parameter', 'Value', 'Unit', 'Meaning'}, ...
    'ColumnEditable', [false true false false], ...
    'ColumnWidth', {70, 95, 40, 'auto'}, 'RowName', {});
bDev = uigridlayout(gDev, [1 3]);
bDev.Padding = [0 0 0 0];
uibutton(bDev, 'Text', 'Reference profile', 'ButtonPushedFcn', @onReferenceDevice, ...
    'Tooltip', 'Reference profile of the article (Table 3)');
uibutton(bDev, 'Text', 'Load device...', 'ButtonPushedFcn', @onLoadDevice, ...
    'Tooltip', 'Load a struct with VTEAM fields from a .mat file');
uibutton(bDev, 'Text', 'Save device...', 'ButtonPushedFcn', @onSaveDevice);
uilabel(gDev, 'FontSize', 11, 'Text', { ...
    'Polarity as in the article: von > 0, voff < 0, kon < 0, koff > 0.', ...
    'A positive voltage above von drives the device to Ron (SET),', ...
    'a negative voltage below voff drives it to Roff (RESET).'});

% ---- Tolerances tab ------------------------------------------------------------
tTol = uitab(tgIn, 'Title', 'Tolerances');
gTol = uigridlayout(tTol, [7 2]);
gTol.RowHeight = {22, 22, 22, 50, '1x', 30, 22};
gTol.ColumnWidth = {200, '1x'};
uilabel(gTol, 'Text', 'Tolerance definition');
hTolMode = uidropdown(gTol, 'Items', {'ON / OFF sides', 'Per parameter'}, ...
    'ValueChangedFcn', @onTolMode);
uilabel(gTol, 'Text', 'ON-side tolerance (%)');
hTolOn = uieditfield(gTol, 'numeric', 'Value', 15, 'Limits', [0 99], ...
    'ValueChangedFcn', @onTolOnOff);
uilabel(gTol, 'Text', 'OFF-side tolerance (%)');
hTolOff = uieditfield(gTol, 'numeric', 'Value', 30, 'Limits', [0 99], ...
    'ValueChangedFcn', @onTolOnOff);
lblSides = uilabel(gTol, 'FontSize', 11, 'Text', { ...
    'ON side: Ron, von, kon, alphaon.  OFF side: Roff, voff, koff, alphaoff.', ...
    'Per parameter: lower and upper multiplier; [1 1] holds a parameter.', ...
    'The paired-family diagnosis needs the ON / OFF definition.'});
lblSides.Layout.Row = 4;  lblSides.Layout.Column = [1 2];
hTol = uitable(gTol, 'Data', tolTable(15, 30), ...
    'ColumnName', {'Parameter', 'Lower x', 'Upper x'}, ...
    'ColumnEditable', [false false false], 'RowName', {}, ...
    'CellEditCallback', @onTolEdit);
hTol.Layout.Row = 5;  hTol.Layout.Column = [1 2];
bTol = uibutton(gTol, 'Text', 'Fill the table from the ON / OFF values', ...
    'ButtonPushedFcn', @onFillTol);
bTol.Layout.Row = 6;  bTol.Layout.Column = [1 2];
hCorners = uilabel(gTol, 'FontWeight', 'bold', 'Text', '');
hCorners.Layout.Row = 7;  hCorners.Layout.Column = [1 2];

% ---- Analysis tab -------------------------------------------------------
tAn = uitab(tgIn, 'Title', 'Analysis');
gAn = uigridlayout(tAn, [17 2]);
gAn.RowHeight = repmat({22}, 1, 17);
gAn.ColumnWidth = {215, '1x'};
gAn.Scrollable = 'on';
hVfrom  = numField(gAn, 'Voltage grid, first (V)', 1.00, [-50 50]);
hVstep  = numField(gAn, 'Voltage grid, step (V)', 0.02, [1e-4 10]);
hVto    = numField(gAn, 'Voltage grid, last (V)', 1.60, [-50 50]);
hBudget = numField(gAn, 'Compute-time budget (ns)', 10, [1e-3 1e12]);
hWrite  = numField(gAn, 'Write band (% of endpoint)', 0.1, [1e-6 50]);
hHold   = numField(gAn, 'Retention band (% of endpoint)', 1, [1e-6 50]);
hGuard  = numField(gAn, 'Guard band (% of window width)', 15, [0 99]);
uilabel(gAn, 'Text', 'Operating-point objective');
hObj = uidropdown(gAn, 'Items', {'energy', 'edp', 'delay'});
uilabel(gAn, 'Text', 'Gates');
gGates = uigridlayout(gAn, [1 3]);
gGates.Padding = [0 0 0 0];
hGate = gobjects(1, 3);
for k = 1:3
    hGate(k) = uicheckbox(gGates, 'Text', GATENAME{k}, 'Value', true);
end
uilabel(gAn, 'Text', 'Operand state');
hState = uidropdown(gAn, 'Items', {'bandEdge', 'ideal'}, ...
    'Tooltip', 'bandEdge: logic-1 inputs start at the edge of their write band (article)');
uilabel(gAn, 'Text', 'Input criterion');
hCrit = uidropdown(gAn, 'Items', {'resistance', 'voltage'}, ...
    'Tooltip', 'resistance: an input must stay in its retention band (article)');
hSwR = numField(gAn, 'Switch on-resistance (ohm)', 2, [0 1e6]);
hSwN = numField(gAn, 'Switches in series', 2, [0 100]);
hConv = checkRow(gAn, 'Converged pulse T_op', true, ...
    'Richardson-extrapolated pulse at the operating voltage');
hFam = checkRow(gAn, 'Paired-family diagnosis', true, ...
    'Also run the 36 paired-family corners (slower)');
hPar = checkRow(gAn, 'Parallel pool', true, ...
    'Use parfor if the Parallel Computing Toolbox is installed');
hQuick = checkRow(gAn, 'Quick nominal check', false, ...
    'Nominal device only, no family run, no T_op: locates the window in minutes');
hQuick.ValueChangedFcn = @onTolOnOff;

% ---- Output tab --------------------------------------------------------
tOut = uitab(tgIn, 'Title', 'Output');
gOut = uigridlayout(tOut, [5 3]);
gOut.RowHeight = {22, 22, 22, 60, '1x'};
gOut.ColumnWidth = {120, '1x', 80};
uilabel(gOut, 'Text', 'Output folder');
hDir = uieditfield(gOut, 'text', 'Value', pwd);
uibutton(gOut, 'Text', 'Browse...', 'ButtonPushedFcn', @onBrowse);
uilabel(gOut, 'Text', 'Base name');
hName = uieditfield(gOut, 'text', 'Value', 'safe_vteam');
hName.Layout.Column = [2 3];
hPlot = uicheckbox(gOut, 'Text', 'Also save the article-style figure (PDF)', 'Value', false);
hPlot.Layout.Row = 3;  hPlot.Layout.Column = [1 3];
lOut = uilabel(gOut, 'FontSize', 11, 'Text', { ...
    'Each run writes <name>_results.mat to the output folder.', ...
    'The buttons above the results export the plots (PDF) and', ...
    'the tables (CSV).'});
lOut.Layout.Row = 4;  lOut.Layout.Column = [1 3];

% ---- run buttons ---------------------------------------------------
bRun = uigridlayout(left, [1 2]);
bRun.Layout.Row = 2;
bRun.ColumnWidth = {'2x', '1x'};
bRun.Padding = [0 0 0 0];
hRun = uibutton(bRun, 'Text', 'Run analysis', 'FontWeight', 'bold', ...
    'FontSize', 14, 'ButtonPushedFcn', @onRun);
uibutton(bRun, 'Text', 'Load results...', 'ButtonPushedFcn', @onLoadResults);

% ============================================================ RIGHT: results
right = uigridlayout(main, [2 1]);
right.Layout.Row = 1;  right.Layout.Column = 2;
right.RowHeight = {30, '1x'};
right.Padding = [0 0 0 0];
bar = uigridlayout(right, [1 4]);
bar.ColumnWidth = {'1x', 130, 130, 130};
bar.Padding = [0 0 0 0];
hTitle = uilabel(bar, 'Text', 'No result yet', 'FontWeight', 'bold', 'FontSize', 13);
hSave = uibutton(bar, 'Text', 'Save results...', 'Enable', 'off', ...
    'ButtonPushedFcn', @onSaveResults);
hPdf = uibutton(bar, 'Text', 'Export plots (PDF)', 'Enable', 'off', ...
    'ButtonPushedFcn', @onExportPdf);
hCsv = uibutton(bar, 'Text', 'Export tables (CSV)', 'Enable', 'off', ...
    'ButtonPushedFcn', @onExportCsv);
tgOut = uitabgroup(right);
tgOut.Layout.Row = 2;

% ---- Summary tab ------------------------------------------------------
tSum = uitab(tgOut, 'Title', 'Summary');
gSum = uigridlayout(tSum, [4 1]);
gSum.RowHeight = {150, 120, 120, '1x'};
hCommon = uitextarea(gSum, 'Editable', 'off', 'FontName', 'Consolas', ...
    'FontSize', 13, 'Value', {'Enter the device and the tolerances, then press Run analysis.'});
hGates = uitable(gSum, 'RowName', {}, 'ColumnName', ...
    {'Gate', 'Safe window (V)', 'V* (V)', 'T* (ns)', 'E* (fJ)', 'T*/T_nom', 'Limiting corner'}, ...
    'ColumnWidth', {50, 110, 60, 80, 80, 70, 'auto'});
hFamTab = uitable(gSum, 'RowName', {}, 'ColumnName', ...
    {'Gate', 'Ron x Roff', 'von x voff', 'kon x koff', 'alphaon x alphaoff', 'Joint corners'});
hConvTab = uitable(gSum, 'RowName', {}, 'ColumnName', ...
    {'Gate', 'T base (ps)', 'T half step (ps)', 'T converged (ps)', 'Limiting corner', ...
     'Max operand drift'}, 'ColumnWidth', {50, 90, 100, 110, 'auto', 110});

% ---- Sweep tab --------------------------------------------------------
tSw = uitab(tgOut, 'Title', 'Sweep');
gSw = uigridlayout(tSw, [3 1]);
gSw.RowHeight = {'1x', '0.6x', '1x'};
axs = gobjects(1, 3);
for k = 1:3
    axs(k) = uiaxes(gSw);
end

% ---- Rejections tab ------------------------------------------------------
tRej = uitab(tgOut, 'Title', 'Rejected voltages');
gRej = uigridlayout(tRej, [1 1]);
hRej = uitable(gRej, 'RowName', {});

% ---- Log tab --------------------------------------------------------------
tLog = uitab(tgOut, 'Title', 'Log');
gLog = uigridlayout(tLog, [1 1]);
hLog = uitextarea(gLog, 'Editable', 'off', 'FontName', 'Consolas', 'FontSize', 11);

% ---- status line ----------------------------------------------------------
hStatus = uilabel(main, 'Text', 'Ready.', 'FontColor', [0.25 0.25 0.25]);
hStatus.Layout.Row = 2;  hStatus.Layout.Column = [1 2];

updateCorners();
if nargout > 0, varargout{1} = fig; end


% ======================================================================
%  CALLBACKS (nested: they share the handles above)
% ======================================================================
    function onReferenceDevice(~, ~)
        hDev.Data = deviceTable(cell2mat(PAR(:,2)));
    end

    function onLoadDevice(~, ~)
        [f, p] = uigetfile('*.mat', 'Load a device struct');
        figure(fig);
        if isequal(f, 0), return; end
        S = load(fullfile(p, f));
        d = [];
        if isfield(S, 'device'), d = S.device;
        elseif isfield(S, 'res') && isfield(S.res, 'device'), d = S.res.device;
        else
            fn = fieldnames(S);
            for i = 1:numel(fn)
                if isstruct(S.(fn{i})) && isfield(S.(fn{i}), 'Ron'), d = S.(fn{i}); break; end
            end
        end
        if isempty(d)
            uialert(fig, 'The file holds no struct with VTEAM fields (Ron, Roff, ...).', 'Load device');
            return
        end
        setDevice(d);
        setStatus(sprintf('Device loaded from %s.', f));
    end

    function onSaveDevice(~, ~)
        [d, msg] = readDevice();
        if ~isempty(msg), uialert(fig, msg, 'Device'); return; end
        [f, p] = uiputfile('*.mat', 'Save the device struct', 'device.mat');
        figure(fig);
        if isequal(f, 0), return; end
        device = d; %#ok<NASGU>
        save(fullfile(p, f), 'device');
        setStatus(sprintf('Device saved to %s.', f));
    end

    function onTolMode(~, ~)
        per = strcmp(hTolMode.Value, 'Per parameter');
        hTol.ColumnEditable = [false per per];
        hTolOn.Enable = onoff(~per);
        hTolOff.Enable = onoff(~per);
        if ~per, hTol.Data = tolTable(hTolOn.Value, hTolOff.Value); end
        updateCorners();
    end

    function onTolOnOff(~, ~)
        if strcmp(hTolMode.Value, 'ON / OFF sides')
            hTol.Data = tolTable(hTolOn.Value, hTolOff.Value);
        end
        updateCorners();
    end

    function onFillTol(~, ~)
        hTol.Data = tolTable(hTolOn.Value, hTolOff.Value);
        updateCorners();
    end

    function onTolEdit(~, ~)
        updateCorners();
    end

    function onBrowse(~, ~)
        d = uigetdir(hDir.Value, 'Output folder');
        figure(fig);
        if ~isequal(d, 0), hDir.Value = d; end
    end

    function onRun(~, ~)
        [dev, opts, cmd, msg] = collectInputs();
        if ~isempty(msg), uialert(fig, msg, 'Input'); return; end
        hRun.Enable = 'off';
        dlg = uiprogressdlg(fig, 'Title', 'SAFE-VTEAM', 'Indeterminate', 'on', ...
            'Message', 'Starting the analysis ...');
        t0 = tic;
        opts = [opts, {'ProgressFcn', @(m) onProgress(dlg, m, t0)}];
        setStatus('Running ...');
        try
            [r, logText] = runCaptured(dev, opts);
        catch err
            if isvalid(dlg), close(dlg); end
            hRun.Enable = 'on';
            hLog.Value = splitText(sprintf('%s\n\nERROR: %s', cmd, err.message));
            setStatus('The run stopped with an error.');
            uialert(fig, err.message, 'Run failed');
            return
        end
        if isvalid(dlg), close(dlg); end
        hRun.Enable = 'on';
        lastLog = sprintf('%% command of this run\n%s\n\n%s', cmd, logText);
        showResults(r, lastLog);
        if isfield(r, 'runtime'), tRun = r.runtime; else, tRun = toc(t0); end
        setStatus(sprintf('Finished. Analysis %.1f min, total %.1f min. Results saved in %s.', ...
            tRun/60, toc(t0)/60, fullfile(r.options.OutDir, [r.options.Name '_results.mat'])));
    end

    function onProgress(dlg, m, t0)
        if isvalid(dlg)
            dlg.Message = sprintf('%s\n\nelapsed %.1f min', m, toc(t0)/60);
        end
        setStatus(m);
        drawnow;
    end

    function onLoadResults(~, ~)
        [f, p] = uigetfile('*_results.mat;*.mat', 'Load SAFE-VTEAM results');
        figure(fig);
        if isequal(f, 0), return; end
        S = load(fullfile(p, f));
        if ~isfield(S, 'res') || ~isfield(S.res, 'gate') || ~isfield(S.res, 'common')
            uialert(fig, 'The file holds no SAFE-VTEAM result struct (res).', 'Load results');
            return
        end
        if isfield(S.res, 'device'), setDevice(S.res.device); end
        if isfield(S.res, 'options'), setOptions(S.res.options); end
        showResults(S.res, sprintf('%% loaded from %s', fullfile(p, f)));
        setStatus(sprintf('Results loaded from %s.', f));
    end

    function onSaveResults(~, ~)
        if isempty(res), return; end
        [f, p] = uiputfile('*.mat', 'Save the results', [res.options.Name '_results.mat']);
        figure(fig);
        if isequal(f, 0), return; end
        S.res = res; %#ok<STRNU>
        save(fullfile(p, f), '-struct', 'S', '-v7');
        setStatus(sprintf('Results saved to %s.', f));
    end

    function onExportPdf(~, ~)
        if isempty(res), return; end
        [f, p] = uiputfile('*.pdf', 'Export the plots', [res.options.Name '_sweep.pdf']);
        figure(fig);
        if isequal(f, 0), return; end
        ef = figure('Visible', 'off', 'Color', 'w', 'Units', 'centimeters', ...
            'Position', [2 2 17 21]);
        ea = gobjects(1, 3);
        for i = 1:3
            ea(i) = axes(ef, 'Position', [0.11, 0.06 + (3-i)*0.325, 0.85, 0.22]);
        end
        drawSweep(ea, res);
        try
            exportgraphics(ef, fullfile(p, f), 'ContentType', 'vector', ...
                'BackgroundColor', 'white');
        catch
            print(ef, fullfile(p, f), '-dpdf', '-bestfit');
        end
        close(ef);
        setStatus(sprintf('Plots exported to %s.', f));
    end

    function onExportCsv(~, ~)
        if isempty(res), return; end
        p = uigetdir(res.options.OutDir, 'Folder for the CSV tables');
        figure(fig);
        if isequal(p, 0), return; end
        base = res.options.Name;
        writetable(gateTable(res), fullfile(p, [base '_gates.csv']));
        writetable(sweepTable(res), fullfile(p, [base '_sweep.csv']));
        setStatus(sprintf('Tables written: %s_gates.csv and %s_sweep.csv.', base, base));
    end


% ======================================================================
%  HELPERS THAT USE THE HANDLES
% ======================================================================
    function [d, msg] = readDevice()
        msg = '';
        T = hDev.Data;
        v = T.Value;
        d = struct();
        for i = 1:height(T)
            d.(T.Parameter{i}) = v(i);
        end
        if any(~isfinite(v))
            msg = 'Every device parameter needs a finite numeric value.';
        end
    end

    function setDevice(d)
        T = hDev.Data;
        for i = 1:height(T)
            if isfield(d, T.Parameter{i}), T.Value(i) = d.(T.Parameter{i}); end
        end
        hDev.Data = T;
    end

    function setOptions(o)
        if isfield(o, 'Voltages') && ~isempty(o.Voltages)
            V = sort(o.Voltages(:));
            hVfrom.Value = V(1);  hVto.Value = V(end);
            if numel(V) > 1, hVstep.Value = round(median(diff(V)), 10); end
        end
        setIf(hBudget, o, 'Budget', 1e9);
        setIf(hWrite, o, 'WriteBand', 100);
        setIf(hHold, o, 'HoldBand', 100);
        setIf(hGuard, o, 'GuardFrac', 100);
        setIf(hSwR, o, 'SwitchR', 1);
        setIf(hSwN, o, 'nSwitch', 1);
        if isfield(o, 'Objective'), hObj.Value = lower(o.Objective); end
        if isfield(o, 'OperandState')
            if strcmpi(o.OperandState, 'ideal'), hState.Value = 'ideal';
            else, hState.Value = 'bandEdge'; end
        end
        if isfield(o, 'InputCriterion'), hCrit.Value = lower(o.InputCriterion); end
        if isfield(o, 'Gates')
            for i = 1:3, hGate(i).Value = any(o.Gates == i); end
        end
        if isfield(o, 'Converge'), hConv.Value = logical(o.Converge); end
        if isfield(o, 'Family'),   hFam.Value  = logical(o.Family);   end
        if isfield(o, 'TolOn'),    hTolOn.Value  = 100*o.TolOn;  end
        if isfield(o, 'TolOff'),   hTolOff.Value = 100*o.TolOff; end
        T = tolTable(hTolOn.Value, hTolOff.Value);
        if isfield(o, 'Tolerances') && isstruct(o.Tolerances) && ~isempty(fieldnames(o.Tolerances))
            fn = fieldnames(o.Tolerances);
            for i = 1:numel(fn)
                k = find(strcmp(T.Parameter, fn{i}), 1);
                if ~isempty(k)
                    m = sort(o.Tolerances.(fn{i})(:).');
                    T.Lower(k) = m(1);  T.Upper(k) = m(end);
                end
            end
            hTolMode.Value = 'Per parameter';
        else
            hTolMode.Value = 'ON / OFF sides';
        end
        hTol.Data = T;
        per = strcmp(hTolMode.Value, 'Per parameter');
        hTol.ColumnEditable = [false per per];
        hTolOn.Enable = onoff(~per);  hTolOff.Enable = onoff(~per);
        if isfield(o, 'OutDir') && ~isempty(o.OutDir), hDir.Value = o.OutDir; end
        if isfield(o, 'Name') && ~isempty(o.Name), hName.Value = o.Name; end
        updateCorners();
    end

    function [dev, opts, cmd, msg] = collectInputs()
        opts = {};  cmd = '';
        [dev, msg] = readDevice();
        if ~isempty(msg), return; end
        if hVto.Value <= hVfrom.Value
            msg = 'The last voltage of the grid must be above the first.';  return
        end
        n = round((hVto.Value - hVfrom.Value)/hVstep.Value) + 1;
        if n > 1000
            msg = sprintf('The voltage grid has %d points; use a larger step.', n);  return
        end
        V = linspace(hVfrom.Value, hVfrom.Value + (n-1)*hVstep.Value, n);
        gates = find([hGate.Value]);
        if isempty(gates), msg = 'Select at least one gate.';  return; end
        if isempty(strtrim(hName.Value)) || ~isvarname(strrep(hName.Value, '-', '_'))
            msg = 'The base name must be a plain file name without spaces.';  return
        end
        if ~exist(hDir.Value, 'dir')
            try
                mkdir(hDir.Value);
            catch
                msg = sprintf('Cannot create the output folder %s.', hDir.Value);  return
            end
        end

        quick = hQuick.Value;
        per = strcmp(hTolMode.Value, 'Per parameter');
        if quick
            tolOpts = {'TolOn', 0, 'TolOff', 0};
        elseif per
            T = hTol.Data;
            if any(T.Lower <= 0) || any(T.Lower > T.Upper)
                msg = 'Each multiplier pair needs 0 < lower <= upper.';  return
            end
            tol = struct();
            for i = 1:height(T), tol.(T.Parameter{i}) = [T.Lower(i) T.Upper(i)]; end
            tolOpts = {'TolOn', 0, 'TolOff', 0, 'Tolerances', tol};
        else
            tolOpts = {'TolOn', hTolOn.Value/100, 'TolOff', hTolOff.Value/100};
        end

        opts = [tolOpts, { ...
            'Voltages', V, ...
            'Budget', hBudget.Value*1e-9, ...
            'WriteBand', hWrite.Value/100, ...
            'HoldBand', hHold.Value/100, ...
            'GuardFrac', hGuard.Value/100, ...
            'Objective', hObj.Value, ...
            'Gates', gates, ...
            'SwitchR', hSwR.Value, ...
            'nSwitch', hSwN.Value, ...
            'OperandState', hState.Value, ...
            'InputCriterion', hCrit.Value, ...
            'Converge', hConv.Value && ~quick, ...
            'Family', hFam.Value && ~quick && ~per, ...
            'Parallel', hPar.Value, ...
            'Plot', hPlot.Value, ...
            'OutDir', hDir.Value, ...
            'Name', hName.Value}];
        cmd = commandText(dev, opts);
    end

    function updateCorners()
        if hQuick.Value
            n = 0;
        elseif strcmp(hTolMode.Value, 'Per parameter')
            T = hTol.Data;
            n = sum(T.Lower ~= 1 | T.Upper ~= 1);
        else
            n = 4*(hTolOn.Value > 0) + 4*(hTolOff.Value > 0);
        end
        hCorners.Text = sprintf('Joint corners: 2^%d + nominal = %d', n, 2^n + 1);
    end

    function showResults(r, logText)
        res = r;
        C = r.common;
        L = {};
        if any(isnan(C.window))
            L{end+1} = 'Common safe window : none on this voltage grid';
            L{end+1} = 'See the Rejected voltages tab for the reason at each voltage.';
        else
            L{end+1} = sprintf('Common safe window : %.3f - %.3f V', C.window);
            L{end+1} = sprintf('Operating voltage  : %.3f V', C.V);
            if isfield(C, 'Top') && ~isnan(C.Top)
                L{end+1} = sprintf('Operating pulse    : %.4f ns (converged T_op)', C.Top*1e9);
            else
                L{end+1} = sprintf('Operating pulse    : %.4f ns (base step limits)', C.T*1e9);
            end
            L{end+1} = sprintf('Worst-case energy  : %.2f fJ for one of each gate (pulse set by %s)', ...
                C.Esum*1e15, C.setBy);
        end
        L{end+1} = sprintf('Joint corners      : %d', r.corners);
        if isfield(r, 'runtime')
            L{end+1} = sprintf('Run time           : %.1f min', r.runtime/60);
        end
        if atGridEdge(r)
            L{end+1} = '';
            [le, ge] = edgeMarks();
            L{end+1} = sprintf(['%s or %s in a table: the window reaches the end of the ' ...
                'voltage grid and may extend beyond it.'], le, ge);
        end
        hCommon.Value = L;

        hGates.Data = gateTable(r);
        hFamTab.Data = familyCell(r);
        hConvTab.Data = convCell(r);
        hRej.Data = sweepTable(r);
        hRej.ColumnName = hRej.Data.Properties.VariableNames;

        for i = 1:3, cla(axs(i), 'reset'); end
        drawSweep(axs, r);

        hLog.Value = splitText(logText);
        if any(isnan(C.window))
            hTitle.Text = 'No common safe window on this grid';
        elseif isfield(C, 'Top') && ~isnan(C.Top)
            hTitle.Text = sprintf('Safe window %.3f-%.3f V,  V = %.3f V,  T_op = %.4f ns', ...
                C.window, C.V, C.Top*1e9);
        else
            hTitle.Text = sprintf('Safe window %.3f-%.3f V,  V = %.3f V,  T = %.4f ns', ...
                C.window, C.V, C.T*1e9);
        end
        hSave.Enable = 'on';  hPdf.Enable = 'on';  hCsv.Enable = 'on';
        tgOut.SelectedTab = tSum;
    end

    function setStatus(m)
        hStatus.Text = m;
    end

% ---------------------------------------------- small layout helpers
    function h = numField(parent, label, value, limits)
        uilabel(parent, 'Text', label);
        h = uieditfield(parent, 'numeric', 'Value', value, 'Limits', limits);
    end

    function h = checkRow(parent, label, value, tip)
        uilabel(parent, 'Text', label, 'Tooltip', tip);
        h = uicheckbox(parent, 'Text', '', 'Value', value, 'Tooltip', tip);
    end

    function T = deviceTable(values)
        T = table(PAR(:,1), values(:), PAR(:,3), PAR(:,4), ...
            'VariableNames', {'Parameter', 'Value', 'Unit', 'Meaning'});
    end

    function T = tolTable(tOn, tOff)
        lo = zeros(numel(TOLPAR), 1);  hi = lo;
        for i = 1:numel(TOLPAR)
            if ismember(TOLPAR{i}, ONSIDE), t = tOn/100; else, t = tOff/100; end
            lo(i) = round((1 - t)*1e12)/1e12;
            hi(i) = round((1 + t)*1e12)/1e12;
        end
        T = table(TOLPAR, lo, hi, 'VariableNames', {'Parameter', 'Lower', 'Upper'});
    end

    function setIf(h, o, f, scale)
        if isfield(o, f) && ~isempty(o.(f)), h.Value = o.(f)*scale; end
    end
end


% ======================================================================
%  LOCAL FUNCTIONS (no shared state)
% ======================================================================
function [res, logText] = runCaptured(dev, opts)
% evalc keeps the console report of safe_vteam for the Log tab.
logText = evalc('res = safe_vteam(dev, opts{:});');
end

function s = onoff(tf)
if tf, s = 'on'; else, s = 'off'; end
end

function c = splitText(t)
c = regexp(t, '\r?\n', 'split');
c = c(:);
end

function T = gateTable(r)
n = numel(r.gate);
name = cell(n,1);  win = cell(n,1);  V = nan(n,1);  Tns = nan(n,1);
EfJ = nan(n,1);  rho = nan(n,1);  corner = cell(n,1);
for i = 1:n
    G = r.gate(i);
    name{i} = G.name;
    if any(isnan(G.window)), win{i} = 'none';
    elseif isfield(G, 'intervals') && ~isempty(G.intervals)
        win{i} = intervalText(G.intervals, r.gate(1).sweep.V);
    else, win{i} = sprintf('%.3f - %.3f', G.window); end
    V(i) = G.V;  Tns(i) = G.T*1e9;  EfJ(i) = G.E*1e15;  rho(i) = G.rho;
    corner{i} = char(G.limitingCorner);
end
T = table(name, win, V, Tns, EfJ, rho, corner, 'VariableNames', ...
    {'Gate', 'Window_V', 'V_star_V', 'T_star_ns', 'E_star_fJ', 'T_over_Tnom', 'LimitingCorner'});
end

function C = familyCell(r)
n = numel(r.gate);
fams = {};
if isfield(r, 'R') && ~isempty(r.R) && isfield(r.R{1}, 'CF') && isfield(r.R{1}.CF, 'famName')
    fams = r.R{1}.CF.famName;
end
C = cell(n, 6);
for i = 1:n
    G = r.gate(i);
    C{i,1} = G.name;
    for f = 1:4
        if f <= numel(G.familyWindows) && ~isempty(G.familyWindows{f})
            C{i,1+f} = intervalText(G.familyWindows{f}, r.gate(1).sweep.V);
        elseif f <= numel(fams)
            C{i,1+f} = 'empty';
        else
            C{i,1+f} = 'not run';
        end
    end
    if any(isnan(G.window)), C{i,6} = 'none';
    elseif isfield(G, 'intervals') && ~isempty(G.intervals)
        C{i,6} = intervalText(G.intervals, r.gate(1).sweep.V);
    else, C{i,6} = sprintf('%.3f - %.3f', G.window); end
end
end

function s = intervalText(iv, Vgrid)
% '1.160 - 1.320', or every interval when the window has gaps. With the
% voltage grid given, an edge that lies on the end of the grid is marked
% with <= or >=, since the window may extend beyond the swept range.
if nargin < 2, Vgrid = []; end
[le, ge] = edgeMarks();
tol = 1e-9;
p = cell(1, size(iv,1));
for k = 1:size(iv,1)
    a = sprintf('%.3f', iv(k,1));  b = sprintf('%.3f', iv(k,2));
    if ~isempty(Vgrid)
        if abs(iv(k,1) - min(Vgrid)) < tol, a = [le a]; end
        if abs(iv(k,2) - max(Vgrid)) < tol, b = [ge b]; end
    end
    p{k} = [a ' - ' b];
end
s = strjoin(p, ', ');
end

function [le, ge] = edgeMarks()
if exist('OCTAVE_VERSION', 'builtin'), le = '<='; ge = '>=';
else, le = char(8804); ge = char(8805); end
end

function tf = atGridEdge(r)
% true when any gate or family window reaches the end of the voltage grid
tf = false;
Vg = r.gate(1).sweep.V(:);
for i = 1:numel(r.gate)
    G = r.gate(i);
    w = {};
    if isfield(G, 'intervals'), w{end+1} = G.intervals; end
    if isfield(G, 'familyWindows'), w = [w, G.familyWindows(:)']; end
    for k = 1:numel(w)
        iv = w{k};
        if isempty(iv) || any(isnan(iv(:))), continue; end
        if any(abs(iv(:) - min(Vg)) < 1e-9 | abs(iv(:) - max(Vg)) < 1e-9)
            tf = true;  return
        end
    end
end
end

function C = convCell(r)
C = cell(0, 6);
if ~isfield(r, 'convergence') || isempty(r.convergence), return; end
for i = 1:numel(r.convergence)
    s = r.convergence(i);
    drift = '';
    if isfield(r, 'drift') && numel(r.drift) >= i
        drift = sprintf('%.2e', r.drift(i).maxDrift);
    end
    C(end+1, :) = {s.gate, sprintf('%.4f', s.Tbase*1e12), sprintf('%.4f', s.Tfine*1e12), ...
        sprintf('%.4f', s.Tconv*1e12), s.corner, drift}; %#ok<AGROW>
end
end

function T = sweepTable(r)
V = r.gate(1).sweep.V(:);
T = table(V, 'VariableNames', {'V'});
for i = 1:numel(r.gate)
    G = r.gate(i);
    reason = G.sweep.reason(:);
    for k = 1:numel(V)
        if G.sweep.valid(k)
            reason{k} = sprintf('pass, T = %.4f ns, E = %.2f fJ', ...
                G.sweep.T(k)*1e9, G.sweep.E(k)*1e15);
        elseif isempty(reason{k})
            reason{k} = 'rejected';
        end
    end
    T.(G.name) = reason;
end
end

function cmd = commandText(dev, opts)
% MATLAB command that repeats the run from the command line.
fn = fieldnames(dev);
parts = cell(1, numel(fn));
for i = 1:numel(fn)
    parts{i} = sprintf('''%s'',%s', fn{i}, num2str(dev.(fn{i}), 10));
end
cmd = sprintf('device = struct(%s);\nres = safe_vteam(device', strjoin(parts, ', '));
for i = 1:2:numel(opts)
    k = opts{i};  v = opts{i+1};
    if strcmp(k, 'ProgressFcn'), continue; end
    cmd = sprintf('%s, ...\n    ''%s'', %s', cmd, k, valueText(v));
end
cmd = sprintf('%s);', cmd);
end

function s = valueText(v)
if ischar(v)
    s = sprintf('''%s''', v);
elseif islogical(v) && isscalar(v)
    if v, s = 'true'; else, s = 'false'; end
elseif isstruct(v)
    fn = fieldnames(v);  p = cell(1, numel(fn));
    for i = 1:numel(fn), p{i} = sprintf('''%s'',%s', fn{i}, valueText(v.(fn{i}))); end
    s = sprintf('struct(%s)', strjoin(p, ', '));
elseif isnumeric(v) && numel(v) > 5 && all(abs(diff(diff(v(:)))) < 1e-9)
    s = sprintf('linspace(%s, %s, %d)', num2str(v(1), 10), num2str(v(end), 10), numel(v));
elseif isnumeric(v) && isscalar(v)
    s = num2str(v, 10);
elseif isnumeric(v)
    s = ['[' strjoin(arrayfun(@(x) num2str(x, 10), v(:).', 'UniformOutput', false), ' ') ']'];
else
    s = '[]';
end
end

function drawSweep(axs, r)
% (1) common pulse over the joint corners, (2) accepted voltages,
% (3) worst-case energy; one colour per gate. The common window is drawn
% first, so that it lies behind the data.
col = [0.000 0.447 0.741; 0.850 0.325 0.098; 0.466 0.674 0.188];
n = numel(r.gate);
C = r.common;
Vall = r.gate(1).sweep.V(:);
pad = 0.02*max(max(Vall) - min(Vall), 0.1);
xl = [min(Vall) - pad, max(Vall) + pad];

% y limits from the data
Tv = [];  Ev = [];
for i = 1:n
    S = r.gate(i).sweep;  ok = logical(S.valid(:));
    Tv = [Tv; S.T(ok); S.Tnominal(:)]; %#ok<AGROW>
    Ev = [Ev; S.E(ok)]; %#ok<AGROW>
end
if isempty(Ev), Emax = 1; else, Emax = max(Ev)*1e15; end
yl = {logLimits(Tv*1e9), [0.5 n+0.5], [0 1.15*Emax]};

for a = 1:3
    hold(axs(a), 'on');  grid(axs(a), 'on');  box(axs(a), 'on');
    if a == 1, set(axs(a), 'YScale', 'log'); end
    xlim(axs(a), xl);  ylim(axs(a), yl{a});
    if ~any(isnan(C.window))
        patch(axs(a), [C.window(1) C.window(2) C.window(2) C.window(1)], ...
            yl{a}([1 1 2 2]), [0.86 0.94 0.86], 'EdgeColor', 'none', ...
            'HandleVisibility', 'off');
    end
end

hT = gobjects(0);  nT = {};  hE = gobjects(0);  nE = {};
for i = 1:n
    G = r.gate(i);  S = G.sweep;  c = col(min(i,3), :);
    V = S.V(:);  ok = logical(S.valid(:));
    T = S.T(:);  T(~ok) = nan;
    E = S.E(:);  E(~ok) = nan;
    plot(axs(1), V, S.Tnominal(:)*1e9, '--', 'Color', c, 'LineWidth', 1.0, ...
        'HandleVisibility', 'off');
    hT(end+1) = plot(axs(1), V, T*1e9, '-o', 'Color', c, 'MarkerFaceColor', c, ...
        'MarkerSize', 4, 'LineWidth', 1.4); %#ok<AGROW>
    nT{end+1} = G.name; %#ok<AGROW>
    if any(ok)
        plot(axs(2), V(ok), i*ones(nnz(ok),1), 's', 'Color', c, 'MarkerFaceColor', c, ...
            'MarkerSize', 7);
    end
    if any(~ok)
        plot(axs(2), V(~ok), i*ones(nnz(~ok),1), 'x', 'Color', [0.45 0.45 0.45], ...
            'MarkerSize', 8, 'LineWidth', 1.4);
    end
    hE(end+1) = plot(axs(3), V, E*1e15, '-o', 'Color', c, 'MarkerFaceColor', c, ...
        'MarkerSize', 4, 'LineWidth', 1.4); %#ok<AGROW>
    nE{end+1} = G.name; %#ok<AGROW>
end
hT(end+1) = plot(axs(1), nan, nan, '--', 'Color', [0.45 0.45 0.45], 'LineWidth', 1.0);
nT{end+1} = 'nominal device, dashed';

ylabel(axs(1), 'Pulse T (ns)');
title(axs(1), 'Common pulse over the joint corners');
ylabel(axs(2), 'Gate');
title(axs(2), 'Accepted voltages (filled) and rejected voltages (x)');
set(axs(2), 'YTick', 1:n, 'YTickLabel', {r.gate.name});
ylabel(axs(3), 'Worst-case energy (fJ)');
title(axs(3), 'Worst-case device energy at the common pulse');
for a = 1:3, xlabel(axs(a), 'Compute voltage (V)'); end

% operating voltage, drawn before the legends and kept out of them
if ~any(isnan(C.window)) && ~isnan(C.V)
    for a = 1:3
        plot(axs(a), [C.V C.V], yl{a}, 'k-', 'LineWidth', 1.2, 'HandleVisibility', 'off');
    end
    if isfield(C, 'Top') && ~isnan(C.Top), Tsel = C.Top; else, Tsel = C.T; end
    text(axs(1), C.window(2) + 1.5*pad, Tsel*1e9, ...
        sprintf('V = %.3f V\nT = %.4f ns', C.V, Tsel*1e9), ...
        'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle', 'FontSize', 9);
end
legend(axs(1), hT, nT, 'Location', 'northeast');
legend(axs(3), hE, nE, 'Location', 'northeast');
end

function lim = logLimits(v)
v = v(isfinite(v) & v > 0);
if isempty(v), lim = [0.1 10]; return; end
lim = [min(v)/1.6, max(v)*1.6];
end
