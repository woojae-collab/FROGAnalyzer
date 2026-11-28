classdef FROGAnalyzer < handle
    %FROGANALYZER  Ultrashort-pulse characterization by FROG (GUI).
    %
    %   Retrieves the intensity and phase of an ultrashort laser pulse from
    %   a frequency-resolved optical gating (FROG) trace, and simulates
    %   FROG traces of test pulses.
    %
    %   Usage:
    %       >> FROGAnalyzer              % open the program
    %       >> FROGAnalyzer.selfTest     % check the numerical core
    %
    %   Geometries:
    %       SHG, PG, TG (two delay schemes), SD, THG and XFROG (SFG, DFG,
    %       polarization gate) with a known reference pulse.
    %
    %   Retrieval algorithms:
    %       COPRA  - common pulse retrieval algorithm (default; all
    %                geometries). A local stage (one delay at a time, in
    %                random order) is followed by a global least-squares
    %                stage.
    %       PCGPA  - principal components generalized projections.
    %       Both start from several initial guesses (multi-start) and go
    %       on from the best one.
    %
    %   Data file format (CSV / DAT / TXT, comma/tab/space delimited),
    %   the same layout as for TRSpecAnalyzer:
    %       First row  : [corner, t1, ..., tN]      delay
    %       First col  : [corner, l1, ..., lM]      wavelength
    %       Interior   : intensity matrix (M x N)
    %   The transposed layout (rows = delays) can be chosen in the Data
    %   tab. Delays in fs, ps or as stage position (um, mm; delay =
    %   2 x / c); spectral axis in nm or THz.
    %
    %   Work flow:
    %     1. Geometry: choose it at the top left.
    %     2. Data tab: load the trace and set background subtraction.
    %        The raw data may cover a much wider spectral range than the
    %        trace (e.g. 170-900 nm with scattered fundamental light):
    %        on loading, "Find trace" sets the wavelength range to the
    %        signal that changes with delay. The range can also be
    %        typed, dragged up or down on the image of the raw data, or
    %        set there by two clicks (Esc cancels). The fields show the
    %        part of the range in use: when the Grid tab makes the
    %        frequency window of the grid smaller, they narrow with it;
    %        the range that was set comes back when the window grows.
    %        Optional: the spectrum of the pulse measured with a
    %        spectrometer (two columns: nm, intensity; raw data with
    %        dark level are fine). It is drawn with the retrieved
    %        spectrum; for SHG it switches on the frequency-marginal
    %        correction (Grid tab); it can be used as a constraint in
    %        the retrieval (Retrieve tab). And the reference pulse of an
    %        XFROG measurement.
    %     3. Grid tab: the trace is put on an N x N Fourier grid
    %        (delay step = time step dt, frequency step = 1 / (N dt)).
    %        N, dt, the center wavelength and the zero delay are chosen
    %        from the data whenever the crop range changes, and by
    %        "Auto grid"; they can be changed by hand afterwards.
    %        Noise filters (optional, in this order): median filter of
    %        low values, Fourier low-pass filter, corner suppression.
    %        Frequency-marginal correction (SHG): only frequencies where
    %        the marginal is above a set percentage of its peak (2 %)
    %        are corrected, by a factor between 1/x and x (x = 10).
    %     4. Retrieve tab: Run. The windows on the right show measured
    %        and retrieved trace and their difference (top row), the
    %        pulse in time above its spectrum, the convergence and a
    %        table of results.
    %        With "Show the run live" they follow the run (best field
    %        so far, up to 20 pictures a second). Plots: the wheel zooms,
    %        a drag pans; a double click or "Reset view" (right click)
    %        returns to the full view; the right-click menu also copies
    %        or saves the picture of a plot and shows its axes toolbar
    %        ("Show toolbar"; hidden by default, as its button covers the
    %        end of the title).
    %        "Spectral axis": on a frequency axis (THz) the plots show
    %        intensity per unit frequency, the values the retrieval
    %        fits; on a wavelength axis (nm) traces, marginals and
    %        spectra are shown per unit wavelength (Jacobian c/lambda^2).
    %        The retrieval and G do not depend on this choice.
    %     5. Export results (text files) or a picture of the window.
    %        The two trace files follow "Spectral axis" in the same way
    %        (unnormalized); the spectrum file lists both axes.
    %   Simulator tab: trace of a test pulse (chirp, self-phase
    %   modulation, double pulse, noise); after a retrieval the true
    %   pulse is drawn dashed and the error of the field is listed.
    %
    %   Conventions:
    %     - Positive delay: the delayed (gate) beam arrives later.
    %         SHG   E(t) E(t-tau)          PG   E(t) |E(t-tau)|^2
    %         SD    E(t)^2 E*(t-tau)       THG  E(t)^2 E(t-tau)
    %         TG (E1 or E3 delayed)  |E(t)|^2 E(t-tau)
    %         TG (E2 delayed)        E(t)^2 E*(t-tau)
    %         XFROG E(t) G(t-tau), G = Eref (SFG), Eref* (DFG),
    %               |Eref|^2 (PG)
    %     - Phases as in R. Trebino's book:
    %         E(t) = sqrt(I(t)) exp(i[w0 t - phi(t)]),
    %         E(w) = sqrt(S(w)) exp(-i varphi(w)).
    %       Group delay = d(varphi)/dw; positive GDD = up-chirp (as
    %       after normal dispersion).
    %     - FROG error G = rms of (measured - mu * retrieved) over all
    %       N x N points, the measured trace having peak 1.
    %     - SHG-FROG cannot tell E(t) from E*(-t) (direction of time,
    %       sign of the spectral phase): see "Reverse time" in the
    %       Retrieve tab.
    %
    %   Methods (the user manual lists more references):
    %     COPRA: Geib, Zilk, Pertsch, Eilenberger, Optica 6, 495 (2019).
    %     PCGPA: Kane, IEEE J. Quantum Electron. 35, 421 (1999).
    %     FROG:  Trebino et al., Rev. Sci. Instrum. 68, 3277 (1997).
    %
    %   Author: Woojae Kim (written with Claude Code)
    %           ULS Lab, Department of Chemistry, Yonsei University
    %
    %   Version 1.0.0 (2026-11-27). The number is the constant
    %   FROGAnalyzer.Version (major.minor.patch): it is shown in the
    %   title of the main window and written into the first lines of
    %   exported files. Changes are listed in CHANGELOG.md.
    %
    %   Requires MATLAB R2020b or later. No additional toolboxes.

    % =====================================================================
    properties (Constant)
        % Version of the program, major.minor.patch, and its date.
        Version     = '1.0.0';
        VersionDate = '2026-11-27';
        % Live display of a run ("Show the run live", Retrieve tab):
        LiveInterval = 0.05   % s, shortest time from the start of one
                              % picture to the next (20 a second)
        LiveShare    = 0.5    % largest share of the run time the
                              % pictures may take
        LiveMaxPause = 0.3    % s, longest pause after a picture
        % Smallest margins (pixels: left, right, top, bottom) around the
        % plot boxes on the right; they grow, for all plots alike, when
        % the labels need more room.
        PlotMargins  = [62 60 30 48]
        ConvMargins  = [28 44]  % top, bottom of the convergence plot
    end

    properties (Access = public)
        % ---- raw data (as loaded) ----
        source      = 'none'   % 'none' | 'file' | 'sim'
        rawFile     = ''
        rawDelay    = []       % fs, 1 x M0 (ascending)
        rawWl       = []       % nm, 1 x K0 (ascending)
        cropW       = []       % wavelength range set by the user (nm); the
                               % Data tab shows the part of it in use
        rawI        = []       % M0 x K0 (delay x wavelength)
        rawIsFreq   = false    % true: intensity is per unit frequency
        % ---- optional data ----
        specFile    = ''
        specWl      = []       % nm
        specI       = []       % per unit wavelength
        refFile     = ''
        refT        = []       % fs
        refI        = []
        refPhi      = []       % rad (Trebino sign)
        % ---- retrieval grid ----
        N           = 128
        dt          = 4        % fs
        f0sig       = []       % 1/fs, center frequency of the trace grid
        tauG        = []       % 1 x N delays (fs)
        fG          = []       % 1 x N absolute signal frequencies (1/fs)
        Tbase       = []       % N x N trace on the grid before cleaning
        T           = []       % N x N trace used for the retrieval
        margData    = []       % SHG marginal check
        % ---- result ----
        Eraw        = []       % field as retrieved
        E           = []       % field as displayed
        G           = NaN
        mu          = NaN
        Tret        = []
        hist        = []
        params      = []
        fieldErr    = NaN
        truth       = []       % simulated field (same grid)
        allowReversal = true
        % ---- run state ----
        running     = false
        stopFlag    = false
        liveState   = []       % live display of a run (see iterCallback)
        lastDir     = ''
        % ---- GUI handles ----
        fig
        ddGeom
        tabs
        % Data tab
        lblFile
        ddLayout
        ddDelayUnit
        ddSpecUnit
        cbFlipDelay
        ddBg
        edBgEdge
        edBgConst
        edCropD1
        edCropD2
        edCropW1
        edCropW2
        ddRawScale
        lblSpec
        ddRefSrc
        edRefWl
        edRefFwhm
        edRefGdd
        lblRef
        axRaw
        % mouse selection of the wavelength range on axRaw
        dragRaw     = false
        dragY0      = NaN
        dragY1      = NaN
        hDragBand   = []
        % Grid tab
        ddN
        edDt
        edCenterWl
        edTau0
        cbJacobian
        cbAutoThr
        cbClip
        edThr
        cbSym
        cbMargCorr
        edMargLevel
        edMargMax
        cbLowpass
        edLpRadius
        cbCorner
        edCornerD
        cbMedian
        edMedLevel
        txtInfo
        axMarg
        % Retrieve tab
        ddAlgo
        edIter
        edStarts
        edTrial
        cbContinue
        cbTwin
        cbSpec
        edSpecW
        cbLive
        btnRun
        btnStop
        lblRun
        btnFitTau0
        ddSpecAxis
        ddScale
        edPhaseThr
        cbCenter
        btnReverse
        % Simulator tab
        edSimWl
        edSimFwhm
        ddSimShape
        edSimGdd
        edSimTod
        edSimFod
        edSimSpm
        edSimDblAmp
        edSimDblSep
        edSimDblPhase
        ddSimN
        cbSimAutoDt
        edSimDt
        edSimNoiseAdd
        edSimNoiseMult
        % plots
        axMeas
        axRet
        axRes
        axTime
        axSpec
        axConv
        tblRes
        lblStatus
    end

    % =====================================================================
    methods
        % ========== Constructor ==========
        function app = FROGAnalyzer()
            app.createGUI();
            app.drawAll();
            app.setStatus(['Load a trace (Data tab) or generate one ' ...
                '(Simulator tab).']);
        end

        % =================================================================
        % GUI construction
        % =================================================================
        function createGUI(app)
            app.fig = uifigure('Name', ['FROG Analyzer v' app.Version], ...
                'Position', app.fitFigurePosition(1520, 880), ...
                'CloseRequestFcn', @(~,~) app.onClose());
            app.applyLightTheme(app.fig);
            % Drag handlers stay attached; they do nothing until a click
            % on the image of the raw data starts a drag.
            app.fig.WindowButtonDownFcn   = @(~,~) app.onFigDown();
            app.fig.WindowButtonMotionFcn = @(~,~) app.onRawMotion();
            app.fig.WindowButtonUpFcn     = @(~,~) app.onRawUp();
            app.fig.WindowKeyPressFcn     = @(~,ev) app.onKeyPress(ev);

            gl = uigridlayout(app.fig, [2, 2]);
            gl.RowHeight     = {'1x', 22};
            gl.ColumnWidth   = {410, '1x'};
            gl.RowSpacing    = 4;
            gl.ColumnSpacing = 8;
            gl.Padding       = [8 6 8 8];

            % ---- left column: geometry + tabs ----
            left = uigridlayout(gl, [2, 1]);
            left.Layout.Row = 1;  left.Layout.Column = 1;
            left.RowHeight = {26, '1x'};
            left.RowSpacing = 6;  left.Padding = [0 0 0 0];

            top = uigridlayout(left, [1, 2]);
            top.Layout.Row = 1;  top.Layout.Column = 1;
            top.ColumnWidth = {75, '1x'};
            top.Padding = [0 0 0 0];
            h = uilabel(top, 'Text', 'Geometry:', 'FontWeight', 'bold');
            FROGAnalyzer.place(h, 1, 1);
            app.ddGeom = uidropdown(top, ...
                'Items', {'SHG-FROG', 'PG-FROG', ...
                          'TG-FROG (E1 or E3 delayed)', ...
                          'TG-FROG (E2 delayed)', 'SD-FROG', ...
                          'THG-FROG', 'XFROG (SFG)', 'XFROG (DFG)', ...
                          'XFROG (polarization gate)'}, ...
                'ItemsData', {'shg', 'pg', 'tg1', 'tg2', 'sd', 'thg', ...
                              'xsfg', 'xdfg', 'xpg'}, ...
                'Value', 'shg', ...
                'Tooltip', ['Nonlinear process of the measurement. TG: ' ...
                    'E1 and E3 are the two beams that enter the signal ' ...
                    'without complex conjugation, E2 the conjugated one.'], ...
                'ValueChangedFcn', @(~,~) app.guard(@() app.onGeometryChanged()));
            FROGAnalyzer.place(app.ddGeom, 1, 2);

            app.tabs = uitabgroup(left);
            app.tabs.Layout.Row = 2;  app.tabs.Layout.Column = 1;
            app.buildDataTab(uitab(app.tabs, 'Title', 'Data'));
            app.buildGridTab(uitab(app.tabs, 'Title', 'Grid'));
            app.buildRetrieveTab(uitab(app.tabs, 'Title', 'Retrieve'));
            app.buildSimTab(uitab(app.tabs, 'Title', 'Simulator'));

            % ---- right column: plots ----
            % top: the three traces; below: the pulse above the
            % spectrum, both two columns wide; on the right the
            % convergence and the table of results
            right = uigridlayout(gl, [3, 3]);
            right.Layout.Row = 1;  right.Layout.Column = 2;
            right.RowHeight   = {'1x', '0.6x', '0.6x'};
            right.ColumnWidth = {'1x', '1x', '1x'};
            right.Padding = [0 0 0 0];
            right.RowSpacing = 6;  right.ColumnSpacing = 6;
            % Every plot sits in a panel and keeps the same margins in
            % pixels (left, right, top, bottom) for the labels, so the
            % plot boxes of one column have the same width and line up.
            m = app.PlotMargins;
            app.axMeas = app.plotAxes(right, 1, 1, m);
            app.axRet  = app.plotAxes(right, 1, 2, m);
            app.axRes  = app.plotAxes(right, 1, 3, m);
            app.axTime = app.plotAxes(right, 2, [1 2], m);
            app.axSpec = app.plotAxes(right, 3, [1 2], m);
            rb = uigridlayout(right, [2, 1]);
            FROGAnalyzer.place(rb, [2 3], 3);
            rb.RowHeight = {'1x', 292};     % table: header + 11 rows
            rb.Padding = [0 0 0 0];  rb.RowSpacing = 4;
            app.axConv = app.plotAxes(rb, 1, 1, [m(1), m(2), app.ConvMargins]);
            app.tblRes = uitable(rb, ...
                'ColumnName', {'Quantity', 'Value'}, ...
                'RowName', {}, ...
                'ColumnEditable', [false false], ...
                'Data', cell(0, 2));
            FROGAnalyzer.place(app.tblRes, 2, 1);

            % ---- status line ----
            app.lblStatus = uilabel(gl, 'Text', '', ...
                'FontColor', [0.25 0.25 0.25]);
            app.lblStatus.Layout.Row = 2;  app.lblStatus.Layout.Column = [1 2];
        end

        function buildDataTab(app, tab)
            g = uigridlayout(tab, [24, 3]);
            g.ColumnWidth = {150, '1x', '1x'};
            g.RowSpacing = 4;  g.ColumnSpacing = 6;  g.Padding = [8 8 8 8];
            r = 0;

            r = r + 1;
            h = uibutton(g, 'Text', 'Load trace...', ...
                'ButtonPushedFcn', @(~,~) app.guard(@() app.onLoadTrace()));
            FROGAnalyzer.place(h, r, [1 3]);
            r = r + 1;
            app.lblFile = uilabel(g, 'Text', 'No file loaded', ...
                'FontColor', [0.3 0.3 0.3]);
            FROGAnalyzer.place(app.lblFile, r, [1 3]);

            r = r + 1;
            app.ddLayout = app.addDrop(g, r, 'File layout:', ...
                {'Wavelength rows, delay columns', ...
                 'Delay rows, wavelength columns'}, ...
                {'wlrows', 'delayrows'}, 'wlrows', ...
                @() app.onFileOptionChanged(), ...
                ['First row and first column of the file hold the two ' ...
                 'axes. Default: first row = delays, first column = ' ...
                 'wavelengths.']);
            r = r + 1;
            app.ddDelayUnit = app.addDrop(g, r, 'Delay unit:', ...
                {'fs', 'ps', 'um (stage position)', 'mm (stage position)'}, ...
                {'fs', 'ps', 'um', 'mm'}, 'fs', ...
                @() app.onFileOptionChanged(), ...
                ['Stage position: delay = 2 x / c (beam folded once by ' ...
                 'the delay stage).']);
            r = r + 1;
            app.ddSpecUnit = app.addDrop(g, r, 'Spectral unit:', ...
                {'nm', 'THz'}, {'nm', 'thz'}, 'nm', ...
                @() app.onFileOptionChanged(), ...
                ['nm: intensity per unit wavelength (spectrometer). ' ...
                 'THz: intensity per unit frequency.']);
            r = r + 1;
            app.cbFlipDelay = uicheckbox(g, 'Text', 'Reverse the delay axis', ...
                'Value', false, ...
                'Tooltip', ['Use if the gate beam arrives earlier for ' ...
                    'larger delay values in the file.'], ...
                'ValueChangedFcn', @(~,~) app.guard(@() app.onFileOptionChanged()));
            FROGAnalyzer.place(app.cbFlipDelay, r, [1 3]);

            r = r + 1;
            app.ddBg = app.addDrop(g, r, 'Background:', ...
                {'Edge delays (per wavelength)', 'Corners (one value)', ...
                 'Constant', 'None'}, ...
                {'edge', 'corner', 'constant', 'none'}, 'edge', ...
                @() app.onPrepChanged(), ...
                ['Edge delays: for each wavelength the mean of the ' ...
                 'first and last delays of the crop range is subtracted ' ...
                 '(dark spectrum, stray light of the single beams).']);
            r = r + 1;
            app.edBgEdge = app.addNum(g, r, 'Edge delays (number):', 3, ...
                '%d', [1 1000], @() app.onPrepChanged(), ...
                'Number of delays at each end used for the background.');
            r = r + 1;
            app.edBgConst = app.addNum(g, r, 'Constant value:', 0, ...
                '%.6g', [-Inf Inf], @() app.onPrepChanged(), ...
                'Used with Background = Constant.');

            r = r + 1;
            [app.edCropD1, app.edCropD2] = app.addPair(g, r, ...
                'Delay range (fs):', @() app.onCropChanged(), ...
                'Crop range of the delay axis.');
            r = r + 1;
            [app.edCropW1, app.edCropW2] = app.addPair(g, r, ...
                'Wavelength range (nm):', @() app.onCropWTyped(), ...
                ['Crop range of the wavelength axis. It shows the part ' ...
                 'in use, within the data and the frequency window of ' ...
                 'the grid, so that it narrows when the Grid tab makes ' ...
                 'the window smaller; the range you set is kept and ' ...
                 'comes back when the window grows again. It can also ' ...
                 'be dragged up or down on the image of the raw data, ' ...
                 'or set there by two clicks.']);
            r = r + 1;
            h = uibutton(g, 'Text', 'Find trace', ...
                'Tooltip', ['Sets the wavelength range to the signal ' ...
                    'that changes with delay (the FROG trace); light ' ...
                    'that does not change with delay, such as scattered ' ...
                    'fundamental, is left out. Done on loading as well.'], ...
                'ButtonPushedFcn', @(~,~) app.guard(@() app.onFindTrace()));
            FROGAnalyzer.place(h, r, 1);
            h = uibutton(g, 'Text', 'Reset crop range', ...
                'Tooltip', 'Full delay and wavelength range of the file.', ...
                'ButtonPushedFcn', @(~,~) app.guard(@() app.onResetCrop()));
            FROGAnalyzer.place(h, r, [2 3]);

            r = r + 1;
            h = uilabel(g, 'Text', 'Optional', 'FontWeight', 'bold');
            FROGAnalyzer.place(h, r, [1 3]);
            r = r + 1;
            h = uibutton(g, 'Text', 'Load spectrum...', ...
                'Tooltip', ['Spectrum of the pulse measured with a ' ...
                    'spectrometer: two columns, wavelength (nm) and ' ...
                    'intensity. Drawn with the retrieved spectrum; for ' ...
                    'SHG it also gives the frequency-marginal check ' ...
                    '(Grid tab).'], ...
                'ButtonPushedFcn', @(~,~) app.guard(@() app.onLoadSpectrum()));
            FROGAnalyzer.place(h, r, 1);
            app.lblSpec = uilabel(g, 'Text', 'none', ...
                'FontColor', [0.3 0.3 0.3]);
            FROGAnalyzer.place(app.lblSpec, r, 2);
            h = uibutton(g, 'Text', 'Clear spectrum', ...
                'Tooltip', ['Remove the loaded spectrum; the ' ...
                    'frequency-marginal correction and the spectral ' ...
                    'constraint are switched off.'], ...
                'ButtonPushedFcn', @(~,~) app.guard(@() app.onClearSpectrum()));
            FROGAnalyzer.place(h, r, 3);

            r = r + 1;
            app.ddRefSrc = app.addDrop(g, r, 'XFROG reference:', ...
                {'Gaussian (parameters below)', 'File (exported E(t))'}, ...
                {'gauss', 'file'}, 'gauss', ...
                @() app.onReferenceChanged(), ...
                ['Reference (gate) pulse of an XFROG measurement. File: ' ...
                 'a *_time.txt file written by "Export results".']);
            r = r + 1;
            app.edRefWl = app.addNum(g, r, 'Ref. wavelength (nm):', 800, ...
                '%.6g', [1 1e6], @() app.onReferenceChanged(), ...
                'Center wavelength of the reference pulse.');
            r = r + 1;
            app.edRefFwhm = app.addNum(g, r, 'Ref. duration (fs):', 35, ...
                '%.6g', [1e-3 1e9], @() app.onReferenceChanged(), ...
                ['Transform-limited duration (FWHM) of the Gaussian ' ...
                 'reference pulse.']);
            r = r + 1;
            app.edRefGdd = app.addNum(g, r, 'Ref. GDD (fs^2):', 0, ...
                '%.6g', [-Inf Inf], @() app.onReferenceChanged(), ...
                'Group delay dispersion of the Gaussian reference pulse.');
            r = r + 1;
            h = uibutton(g, 'Text', 'Load reference...', ...
                'ButtonPushedFcn', @(~,~) app.guard(@() app.onLoadReference()));
            FROGAnalyzer.place(h, r, 1);
            app.lblRef = uilabel(g, 'Text', 'none', ...
                'FontColor', [0.3 0.3 0.3]);
            FROGAnalyzer.place(app.lblRef, r, [2 3]);

            r = r + 1;
            app.ddRawScale = app.addDrop(g, r, 'Image scale:', ...
                {'Linear', 'Square root', 'Logarithmic (3 decades)'}, ...
                {'lin', 'sqrt', 'log'}, 'lin', @() app.drawRaw(), ...
                ['Color scale of the image of the raw data. Square root ' ...
                 'or logarithmic shows a weak trace next to strong ' ...
                 'scattered light.']);
            r = r + 1;
            app.axRaw = uiaxes(g);
            FROGAnalyzer.place(app.axRaw, r, [1 3]);
            g.RowHeight = [repmat({22}, 1, r - 1), {'1x'}];
        end

        function buildGridTab(app, tab)
            g = uigridlayout(tab, [16, 3]);
            g.ColumnWidth = {150, '1x', '1x'};
            g.RowSpacing = 4;  g.ColumnSpacing = 6;  g.Padding = [8 8 8 8];
            r = 0;

            r = r + 1;
            app.ddN = app.addDrop(g, r, 'Grid size N:', ...
                {'64', '128', '256', '512', '1024'}, ...
                {'64', '128', '256', '512', '1024'}, '128', ...
                @() app.onGridSizeChanged(), ...
                ['The trace is put on an N x N grid. A change of N ' ...
                 'sets the time step again from the data.']);
            r = r + 1;
            app.edDt = app.addNum(g, r, 'Time step dt (fs):', 4, ...
                '%.5g', [1e-6 1e9], @() app.onPrepChanged(), ...
                ['Delay step and time step of the grid. Frequency ' ...
                 'range of the grid = 1 / dt.']);
            r = r + 1;
            app.edCenterWl = app.addNum(g, r, 'Trace center (nm):', 400, ...
                '%.6g', [1 1e6], @() app.onPrepChanged(), ...
                ['Wavelength at the center of the frequency axis of ' ...
                 'the grid (signal wavelength, e.g. the second ' ...
                 'harmonic for SHG).']);
            r = r + 1;
            app.edTau0 = app.addNum(g, r, 'Zero delay (fs):', 0, ...
                '%.6g', [-Inf Inf], @() app.onPrepChanged(), ...
                'Delay value of the file that becomes delay zero.');
            r = r + 1;
            h = uibutton(g, 'Text', 'Auto grid', ...
                'Tooltip', ['Choose N, dt, the trace center and the ' ...
                    'zero delay from the data.'], ...
                'ButtonPushedFcn', @(~,~) app.guard(@() app.onAutoGrid()));
            FROGAnalyzer.place(h, r, [2 3]);

            r = r + 1;
            app.cbJacobian = uicheckbox(g, ...
                'Text', 'Convert per nm to per frequency (Jacobian)', ...
                'Value', true, ...
                'Tooltip', ['Multiplies by lambda^2 / c when the ' ...
                    'wavelength axis is changed into a frequency axis.'], ...
                'ValueChangedFcn', @(~,~) app.guard(@() app.onPrepChanged()));
            FROGAnalyzer.place(app.cbJacobian, r, [1 3]);
            r = r + 1;
            app.cbAutoThr = uicheckbox(g, ...
                'Text', 'Automatic threshold (3 x noise)', 'Value', true, ...
                'Tooltip', ['The noise is estimated from the negative ' ...
                    'values that remain after background subtraction; ' ...
                    'values of the trace below three times the noise ' ...
                    'are set to zero. Switch off to type a threshold.'], ...
                'ValueChangedFcn', @(~,~) app.guard(@() app.onPrepChanged()));
            FROGAnalyzer.place(app.cbAutoThr, r, [1 3]);
            r = r + 1;
            app.edThr = app.addNum(g, r, 'Threshold (% of peak):', 0, ...
                '%.4g', [0 100], @() app.onPrepChanged(), ...
                'Values below this fraction of the peak are set to zero.');
            app.edThr.Enable = 'off';
            r = r + 1;
            app.cbClip = uicheckbox(g, ...
                'Text', 'Set negative values to zero', 'Value', false, ...
                'Tooltip', ['Usually off: negative values left by the ' ...
                    'noise keep the fit unbiased; a threshold removes ' ...
                    'them anyway.'], ...
                'ValueChangedFcn', @(~,~) app.guard(@() app.onPrepChanged()));
            FROGAnalyzer.place(app.cbClip, r, [1 3]);
            r = r + 1;
            app.cbSym = uicheckbox(g, ...
                'Text', 'Symmetrize in delay (SHG only)', 'Value', false, ...
                'Tooltip', ['Averages the trace with its mirror image ' ...
                    'in delay. An SHG-FROG trace is symmetric.'], ...
                'ValueChangedFcn', @(~,~) app.guard(@() app.onPrepChanged()));
            FROGAnalyzer.place(app.cbSym, r, [1 3]);
            % noise filters of the grid trace (Fittinghoff et al., JOSA B
            % 12, 1955 (1995)); applied in this order: median, low-pass,
            % corner suppression
            r = r + 1;
            [app.cbMedian, app.edMedLevel] = app.addCheckNum(g, r, ...
                'Median filter (3 x 3) below (%):', false, 5, '%.3g', ...
                [0 100], @() app.onPrepChanged(), ...
                ['Values below this percentage of the peak are replaced ' ...
                 'by the median of their 3 x 3 neighborhood: removes ' ...
                 'isolated noise spikes in the wings and leaves the ' ...
                 'trace itself unchanged.']);
            r = r + 1;
            [app.cbLowpass, app.edLpRadius] = app.addCheckNum(g, r, ...
                'Fourier low-pass filter, radius:', false, 0.5, '%.3g', ...
                [0.01 1], @() app.onPrepChanged(), ...
                ['2D Fourier filter of the grid trace: only spatial ' ...
                 'frequencies within this fraction of the Nyquist ' ...
                 'frequency are kept. Smaller values remove more noise ' ...
                 'but smooth fine structure (use larger values for ' ...
                 'low noise).']);
            r = r + 1;
            [app.cbCorner, app.edCornerD] = app.addCheckNum(g, r, ...
                'Corner suppression, diameter (%):', false, 100, '%.3g', ...
                [10 400], @() app.onPrepChanged(), ...
                ['Multiplies the trace by a round super-Gaussian ' ...
                 'window centered on the grid, half height at this ' ...
                 'diameter (100 % = the edges of the grid): pulls the ' ...
                 'noise at the edges and corners to zero. Distorts the ' ...
                 'trace if the window reaches it.']);
            r = r + 1;
            app.cbMargCorr = uicheckbox(g, ...
                'Text', 'Frequency-marginal correction (SHG, needs spectrum)', ...
                'Value', false, ...
                'Tooltip', ['Scales every frequency of the trace so that ' ...
                    'its frequency marginal equals the autoconvolution ' ...
                    'of the loaded pulse spectrum (corrects for the ' ...
                    'spectral response of crystal and spectrometer).'], ...
                'ValueChangedFcn', @(~,~) app.guard(@() app.onPrepChanged()));
            FROGAnalyzer.place(app.cbMargCorr, r, [1 3]);
            r = r + 1;
            app.edMargLevel = app.addNum(g, r, 'Correct above (%):', 2, ...
                '%.3g', [0 100], @() app.onPrepChanged(), ...
                ['Only frequencies where the frequency marginal of the ' ...
                 'trace is above this percentage of its peak are ' ...
                 'corrected; the others are left as measured (with ' ...
                 'few counts the ratio would mostly amplify noise).']);
            r = r + 1;
            app.edMargMax = app.addNum(g, r, 'Largest factor:', 10, ...
                '%.3g', [1 1e6], @() app.onPrepChanged(), ...
                ['The correction factor is kept between 1/x and x. ' ...
                 'Inside the corrected range, where the ' ...
                 'autoconvolution of the loaded spectrum is zero, the ' ...
                 'factor is 1/x.']);
            app.syncPrepControls();

            r = r + 1;
            app.txtInfo = uitextarea(g, 'Editable', 'off', ...
                'Value', {'No trace.'});
            FROGAnalyzer.place(app.txtInfo, r, [1 3]);
            r = r + 1;
            app.axMarg = uiaxes(g);
            FROGAnalyzer.place(app.axMarg, r, [1 3]);
            g.RowHeight = [repmat({22}, 1, r - 2), {160, '1x'}];
        end

        function buildRetrieveTab(app, tab)
            g = uigridlayout(tab, [20, 3]);
            g.ColumnWidth = {150, '1x', '1x'};
            g.RowSpacing = 4;  g.ColumnSpacing = 6;  g.Padding = [8 8 8 8];
            r = 0;

            r = r + 1;
            app.ddAlgo = app.addDrop(g, r, 'Algorithm:', ...
                {'COPRA', 'PCGPA'}, {'copra', 'pcgpa'}, 'copra', ...
                @() app.noop(), ...
                ['COPRA: local stage, then least-squares (global) ' ...
                 'stage; all geometries. PCGPA: principal components ' ...
                 'generalized projections.']);
            r = r + 1;
            app.edIter = app.addNum(g, r, 'Iterations:', 300, '%d', ...
                [0 1e6], @() app.noop(), ...
                'Number of iterations of the main run.');
            r = r + 1;
            app.edStarts = app.addNum(g, r, 'Initial guesses:', 6, '%d', ...
                [1 100], @() app.noop(), ...
                ['Multi-start: each initial guess (flat phase first, ' ...
                 'then random phases) is iterated "Trial iterations" ' ...
                 'times and the best one goes on. THG-FROG needs more ' ...
                 'guesses (10 or more).']);
            r = r + 1;
            app.edTrial = app.addNum(g, r, 'Trial iterations:', 20, '%d', ...
                [1 10000], @() app.noop(), ...
                'Iterations for each initial guess.');
            r = r + 1;
            app.cbContinue = uicheckbox(g, ...
                'Text', 'Continue from the current result', 'Value', false, ...
                'Tooltip', 'Start from the retrieved field instead of new guesses.');
            FROGAnalyzer.place(app.cbContinue, r, [1 3]);
            r = r + 1;
            app.cbTwin = uicheckbox(g, ...
                'Text', 'Also start from the time-reversed result', ...
                'Value', true, ...
                'Tooltip', ['PG, TG, SD and THG: the time-reversed pulse ' ...
                    'gives a similar trace, and the search can end ' ...
                    'there. A second run starts from the time-reversed ' ...
                    'result and is kept if its FROG error is smaller. ' ...
                    'Not used for SHG (same trace) and XFROG.']);
            FROGAnalyzer.place(app.cbTwin, r, [1 3]);
            r = r + 1;
            app.cbSpec = uicheckbox(g, ...
                'Text', 'Use the measured spectrum in the retrieval', ...
                'Value', false, 'Enable', 'off', ...
                'Tooltip', ['Spectral constraint: after every iteration ' ...
                    'the spectral amplitude of the pulse is pulled to ' ...
                    'the spectrum loaded in the Data tab (by the weight ' ...
                    'below), and the first initial guess is its ' ...
                    'transform-limited pulse. Helps most for PG, TG, SD ' ...
                    'and THG and for noisy traces; the spectrum must be ' ...
                    'that of the same pulse, with a good wavelength ' ...
                    'calibration.']);
            FROGAnalyzer.place(app.cbSpec, r, [1 3]);
            r = r + 1;
            app.edSpecW = app.addNum(g, r, 'Spectrum weight:', 0.5, ...
                '%.3g', [0 1], @() app.noop(), ...
                ['0: the measured spectrum is not used; 1: the spectral ' ...
                 'amplitude is replaced by the measured one in every ' ...
                 'iteration.']);
            app.edSpecW.Enable = 'off';
            r = r + 1;
            app.cbLive = uicheckbox(g, ...
                'Text', 'Show the run live (traces, pulse, convergence)', ...
                'Value', true, ...
                'Tooltip', ['During a run the retrieved trace, the ' ...
                    'difference to the measured trace, the pulse, the ' ...
                    'spectrum and the convergence follow the run (best ' ...
                    'field so far, up to 20 pictures a second; the ' ...
                    'pictures take up to about half of the run time). ' ...
                    'Switch off for the fastest run.']);
            FROGAnalyzer.place(app.cbLive, r, [1 3]);
            r = r + 1;
            app.btnRun = uibutton(g, 'Text', 'Run', 'FontWeight', 'bold', ...
                'ButtonPushedFcn', @(~,~) app.onRun());
            FROGAnalyzer.place(app.btnRun, r, [1 2]);
            app.btnStop = uibutton(g, 'Text', 'Stop', 'Enable', 'off', ...
                'ButtonPushedFcn', @(~,~) app.onStop());
            FROGAnalyzer.place(app.btnStop, r, 3);
            r = r + 1;
            app.lblRun = uilabel(g, 'Text', '');
            FROGAnalyzer.place(app.lblRun, r, [1 3]);
            r = r + 1;
            app.btnFitTau0 = uibutton(g, 'Text', 'Fit zero delay', ...
                'Tooltip', ['PG, TG, SD and THG traces are not symmetric ' ...
                    'in delay, so the center of the trace is only a ' ...
                    'first estimate of the zero delay. This button ' ...
                    'looks for the zero delay with the smallest FROG ' ...
                    'error, starting from the current result, and ' ...
                    'writes it to the Grid tab.'], ...
                'ButtonPushedFcn', @(~,~) app.onFitZeroDelay());
            FROGAnalyzer.place(app.btnFitTau0, r, [1 3]);

            r = r + 1;
            h = uilabel(g, 'Text', 'Display', 'FontWeight', 'bold');
            FROGAnalyzer.place(h, r, [1 3]);
            r = r + 1;
            app.ddSpecAxis = app.addDrop(g, r, 'Spectral axis:', ...
                {'Wavelength (nm)', 'Frequency (THz)'}, {'wl', 'f'}, 'wl', ...
                @() app.drawAll(), 'Spectral axis of all plots.');
            r = r + 1;
            app.ddScale = app.addDrop(g, r, 'Trace scale:', ...
                {'Linear', 'Square root', 'Logarithmic (3 decades)'}, ...
                {'lin', 'sqrt', 'log'}, 'lin', ...
                @() app.drawAll(), 'Color scale of the two traces.');
            r = r + 1;
            app.edPhaseThr = app.addNum(g, r, 'Phase shown above (%):', 1, ...
                '%.4g', [0 100], @() app.onDisplayOptionChanged(), ...
                ['The phase is drawn where the intensity exceeds this ' ...
                 'fraction of its peak. The same limit is used for the ' ...
                 'polynomial fit of the spectral phase (GDD, TOD, FOD).']);
            r = r + 1;
            app.cbCenter = uicheckbox(g, ...
                'Text', 'Center the pulse at t = 0', 'Value', true, ...
                'Tooltip', ['Self-referenced FROG does not give the ' ...
                    'arrival time. Switch off for XFROG, where the time ' ...
                    'is relative to the reference pulse.'], ...
                'ValueChangedFcn', @(~,~) app.guard(@() app.onDisplayOptionChanged()));
            FROGAnalyzer.place(app.cbCenter, r, [1 3]);
            r = r + 1;
            app.btnReverse = uibutton(g, 'Text', 'Reverse time (SHG twin)', ...
                'Tooltip', ['SHG-FROG gives the same trace for E(t) and ' ...
                    'E*(-t). This button changes to the other one ' ...
                    '(opposite sign of the spectral phase).'], ...
                'ButtonPushedFcn', @(~,~) app.guard(@() app.onReverseTime()));
            FROGAnalyzer.place(app.btnReverse, r, [1 3]);

            r = r + 1;
            h = uilabel(g, 'Text', 'Export', 'FontWeight', 'bold');
            FROGAnalyzer.place(h, r, [1 3]);
            r = r + 1;
            h = uibutton(g, 'Text', 'Export results...', ...
                'Tooltip', ['Text files: field in time, spectrum, ' ...
                    'measured and retrieved trace (on the ' ...
                    '"Spectral axis" chosen above), summary.'], ...
                'ButtonPushedFcn', @(~,~) app.guard(@() app.onExport()));
            FROGAnalyzer.place(h, r, [1 3]);
            r = r + 1;
            h = uibutton(g, 'Text', 'Save picture of the window...', ...
                'ButtonPushedFcn', @(~,~) app.guard(@() app.onSavePicture()));
            FROGAnalyzer.place(h, r, [1 3]);
            g.RowHeight = [repmat({22}, 1, r), {'1x'}];
        end

        function buildSimTab(app, tab)
            g = uigridlayout(tab, [22, 3]);
            g.ColumnWidth = {150, '1x', '1x'};
            g.RowSpacing = 4;  g.ColumnSpacing = 6;  g.Padding = [8 8 8 8];
            r = 0;
            nf = @() app.noop();

            r = r + 1;
            app.edSimWl = app.addNum(g, r, 'Center wavelength (nm):', 800, ...
                '%.6g', [1 1e6], nf, 'Center wavelength of the test pulse.');
            r = r + 1;
            app.edSimFwhm = app.addNum(g, r, 'TL duration (fs):', 30, ...
                '%.6g', [1e-3 1e9], nf, ...
                ['Duration (FWHM) of the pulse without any phase ' ...
                 '(transform limit).']);
            r = r + 1;
            app.ddSimShape = app.addDrop(g, r, 'Pulse shape:', ...
                {'Gaussian', 'sech^2'}, {'gauss', 'sech2'}, 'gauss', nf, ...
                'Shape of the transform-limited pulse.');
            r = r + 1;
            app.edSimGdd = app.addNum(g, r, 'GDD (fs^2):', 300, '%.6g', ...
                [-Inf Inf], nf, 'Positive: up-chirp.');
            r = r + 1;
            app.edSimTod = app.addNum(g, r, 'TOD (fs^3):', 0, '%.6g', ...
                [-Inf Inf], nf, 'Third-order dispersion.');
            r = r + 1;
            app.edSimFod = app.addNum(g, r, 'FOD (fs^4):', 0, '%.6g', ...
                [-Inf Inf], nf, 'Fourth-order dispersion.');
            r = r + 1;
            app.edSimSpm = app.addNum(g, r, 'SPM peak phase (rad):', 0, ...
                '%.6g', [-Inf Inf], nf, ...
                ['Self-phase modulation applied after the spectral ' ...
                 'phase: nonlinear phase at the peak of the pulse.']);
            r = r + 1;
            app.edSimDblAmp = app.addNum(g, r, 'Replica amplitude:', 0, ...
                '%.6g', [0 100], nf, ...
                'Field amplitude of a second pulse relative to the first.');
            r = r + 1;
            app.edSimDblSep = app.addNum(g, r, 'Replica delay (fs):', 80, ...
                '%.6g', [-Inf Inf], nf, 'Time of the second pulse.');
            r = r + 1;
            app.edSimDblPhase = app.addNum(g, r, 'Replica phase (rad):', 0, ...
                '%.6g', [-Inf Inf], nf, 'Phase of the second pulse.');
            r = r + 1;
            app.ddSimN = app.addDrop(g, r, 'Grid size N:', ...
                {'64', '128', '256', '512', '1024'}, ...
                {'64', '128', '256', '512', '1024'}, '128', nf, ...
                'Size of the N x N grid of the simulated trace.');
            r = r + 1;
            app.cbSimAutoDt = uicheckbox(g, ...
                'Text', 'Choose the time step automatically', 'Value', true);
            FROGAnalyzer.place(app.cbSimAutoDt, r, [1 3]);
            r = r + 1;
            app.edSimDt = app.addNum(g, r, 'Time step dt (fs):', 4, ...
                '%.5g', [1e-6 1e9], nf, ...
                'Used if the automatic choice is switched off.');
            r = r + 1;
            app.edSimNoiseAdd = app.addNum(g, r, 'Additive noise (%):', ...
                0, '%.4g', [0 100], nf, ...
                ['Gaussian noise at every point of the trace; rms value ' ...
                 'in percent of the peak of the trace.']);
            r = r + 1;
            app.edSimNoiseMult = app.addNum(g, r, 'Signal noise (%):', ...
                0, '%.4g', [0 100], nf, ...
                ['Noise that grows with the square root of the signal ' ...
                 '(rms value at the peak of the trace).']);
            r = r + 1;
            h = uibutton(g, 'Text', 'Generate trace', 'FontWeight', 'bold', ...
                'ButtonPushedFcn', @(~,~) app.guard(@() app.onSimulate()));
            FROGAnalyzer.place(h, r, [1 3]);
            r = r + 1;
            h = uibutton(g, 'Text', 'Save trace as data file...', ...
                'Tooltip', ['Writes the trace as a spectrometer would ' ...
                    'record it (wavelength axis, intensity per nm) in ' ...
                    'the data file format of this program.'], ...
                'ButtonPushedFcn', @(~,~) app.guard(@() app.onSaveSimulated()));
            FROGAnalyzer.place(h, r, [1 3]);
            r = r + 1;
            h = uilabel(g, 'WordWrap', 'on', 'VerticalAlignment', 'top', ...
                'FontColor', [0.3 0.3 0.3], ...
                'Text', ['The geometry at the top is used. For XFROG ' ...
                    'the reference pulse comes from the Data tab. ' ...
                    'After a retrieval the true pulse is drawn dashed.']);
            FROGAnalyzer.place(h, r, [1 3]);
            g.RowHeight = [repmat({22}, 1, r - 1), {'1x'}];
        end

        % ---- small helpers for building rows ----
        function h = addNum(app, g, r, label, value, fmt, lim, fcn, tip)
            lb = uilabel(g, 'Text', FROGAnalyzer.uiText(label), ...
                'HorizontalAlignment', 'right');
            FROGAnalyzer.place(lb, r, 1);
            h = uieditfield(g, 'numeric', 'Value', value, ...
                'Limits', lim, 'ValueDisplayFormat', fmt, ...
                'Tooltip', tip, ...
                'ValueChangedFcn', @(~,~) app.guard(fcn));
            if strcmp(fmt, '%d')
                h.RoundFractionalValues = 'on';
            end
            FROGAnalyzer.place(h, r, [2 3]);
        end

        function [cb, ed] = addCheckNum(app, g, r, text, value, num, fmt, ...
                lim, fcn, tip)
            % Checkbox (columns 1-2) with a number (column 3).
            cb = uicheckbox(g, 'Text', FROGAnalyzer.uiText(text), ...
                'Value', value, 'Tooltip', tip, ...
                'ValueChangedFcn', @(~,~) app.guard(fcn));
            FROGAnalyzer.place(cb, r, [1 2]);
            ed = uieditfield(g, 'numeric', 'Value', num, 'Limits', lim, ...
                'ValueDisplayFormat', fmt, 'Tooltip', tip, ...
                'ValueChangedFcn', @(~,~) app.guard(fcn));
            FROGAnalyzer.place(ed, r, 3);
        end

        function [h1, h2] = addPair(app, g, r, label, fcn, tip)
            lb = uilabel(g, 'Text', FROGAnalyzer.uiText(label), ...
                'HorizontalAlignment', 'right');
            FROGAnalyzer.place(lb, r, 1);
            h1 = uieditfield(g, 'numeric', 'Value', 0, ...
                'ValueDisplayFormat', '%.6g', 'Tooltip', tip, ...
                'ValueChangedFcn', @(~,~) app.guard(fcn));
            FROGAnalyzer.place(h1, r, 2);
            h2 = uieditfield(g, 'numeric', 'Value', 0, ...
                'ValueDisplayFormat', '%.6g', 'Tooltip', tip, ...
                'ValueChangedFcn', @(~,~) app.guard(fcn));
            FROGAnalyzer.place(h2, r, 3);
        end

        function h = addDrop(app, g, r, label, items, data, value, fcn, tip)
            lb = uilabel(g, 'Text', FROGAnalyzer.uiText(label), ...
                'HorizontalAlignment', 'right');
            FROGAnalyzer.place(lb, r, 1);
            h = uidropdown(g, 'Items', FROGAnalyzer.uiText(items), ...
                'ItemsData', data, ...
                'Value', value, 'Tooltip', tip, ...
                'ValueChangedFcn', @(~,~) app.guard(fcn));
            FROGAnalyzer.place(h, r, [2 3]);
        end

        function noop(~)
        end

        function guard(app, fcn)
            % Run a callback; show errors in a dialog instead of the
            % command window.
            try
                fcn();
            catch ME
                app.reportError(ME);
            end
        end

        function reportError(app, ME)
            msg = ME.message;
            if ~isempty(ME.stack)
                msg = sprintf('%s\n\n(In %s, line %d)', msg, ...
                    ME.stack(1).name, ME.stack(1).line);
            end
            if ~isempty(app.fig) && isvalid(app.fig)
                uialert(app.fig, msg, 'Error');
            end
        end

        function setStatus(app, txt)
            if ~isempty(app.lblStatus) && isvalid(app.lblStatus)
                app.lblStatus.Text = txt;
            end
        end

        function pos = fitFigurePosition(~, desiredW, desiredH)
            % Position [x y w h] of a window that fits on the screen.
            try
                ss = get(groot, 'ScreenSize');
                figW = min(desiredW, ss(3) - 40);
                figH = min(desiredH, ss(4) - 100);
                figX = max(20, round((ss(3) - figW) / 2));
                figY = max(40, round((ss(4) - figH) / 2));
            catch
                figW = desiredW;  figH = desiredH;  figX = 80;  figY = 60;
            end
            pos = [figX, figY, figW, figH];
        end

        function applyLightTheme(~, f)
            % The Theme property exists from R2025a on; older releases
            % are light anyway.
            try
                f.Theme = 'light';
            catch
            end
        end

        function resetAxes(app, ax)
            % Clear an axes completely (both y axes, limits, colormap)
            % and keep its place in the layout.
            if isa(ax.Parent, 'matlab.ui.container.GridLayout')
                lay = ax.Layout;
                cla(ax, 'reset');
                try
                    ax.Layout = lay;
                catch
                end
            else
                cla(ax, 'reset');
                app.placePlotAxes(ax);
                app.plotChrome(ax);
            end
            ax.UserData = [];
            ax.Box = 'on';
        end

        function ax = plotAxes(app, parent, row, col, margins)
            % Axes in a panel of a grid cell; the plot box keeps fixed
            % margins in pixels (left, right, top, bottom) to the panel.
            p = uipanel(parent, 'BorderType', 'none', ...
                'AutoResizeChildren', 'off');
            FROGAnalyzer.place(p, row, col);
            p.UserData = margins;
            ax = uiaxes(p, 'Units', 'pixels');
            app.placePlotAxes(ax);
            p.SizeChangedFcn = @(~,~) app.placePlotAxes(ax);
            % Right-click menu. The axes toolbar is hidden unless "Show
            % toolbar" is checked in this menu: its button covers the end
            % of the title. Zoom (wheel) and pan (drag) are built into the
            % axes and work without it.
            setappdata(p, 'toolbarOn', false);
            try
                cm = uicontextmenu(app.fig);
                uimenu(cm, 'Text', 'Reset view', 'MenuSelectedFcn', ...
                    @(~,~) app.guard(@() app.resetView(ax)));
                uimenu(cm, 'Text', 'Copy picture', 'Separator', 'on', ...
                    'MenuSelectedFcn', @(~,~) app.guard(@() copygraphics(ax)));
                uimenu(cm, 'Text', 'Save picture as...', ...
                    'MenuSelectedFcn', @(~,~) app.guard(@() app.savePlot(ax)));
                uimenu(cm, 'Text', 'Show toolbar', 'Separator', 'on', ...
                    'Checked', 'off', 'MenuSelectedFcn', ...
                    @(src,~) app.guard(@() app.toggleToolbar(ax, src)));
                setappdata(p, 'menu', cm);
            catch
            end
            app.plotChrome(ax);
        end

        function plotChrome(~, ax)
            % Axes toolbar as chosen in the right-click menu (off unless
            % "Show toolbar" is checked) and the menu itself (again after
            % every cla reset or plot command, which reset both).
            try
                if isequal(getappdata(ax.Parent, 'toolbarOn'), true)
                    ax.Toolbar.Visible = 'on';
                else
                    ax.Toolbar.Visible = 'off';
                end
            catch
            end
            try
                cm = getappdata(ax.Parent, 'menu');
                if ~isempty(cm) && isvalid(cm)
                    ax.ContextMenu = cm;
                end
            catch
            end
        end

        function toggleToolbar(app, ax, item)
            % Show or hide the axes toolbar of one plot.
            on = ~isequal(getappdata(ax.Parent, 'toolbarOn'), true);
            setappdata(ax.Parent, 'toolbarOn', on);
            if on
                item.Checked = 'on';
            else
                item.Checked = 'off';
            end
            app.plotChrome(ax);
        end

        function resetView(app, ax)
            % Back to the ranges chosen by the program (after zooming or
            % panning with the mouse): the plot is drawn anew.
            if app.running, return; end
            if isequal(ax, app.axMeas) || isequal(ax, app.axRet) || ...
                    isequal(ax, app.axRes)
                app.drawTraces();
            elseif isequal(ax, app.axTime)
                app.drawTime(app.E, true);
            elseif isequal(ax, app.axSpec)
                app.drawSpectrum(app.E, true);
            elseif isequal(ax, app.axConv)
                app.drawConvergence(app.hist);
            else
                return;
            end
            app.alignPlots();
        end

        function savePlot(app, ax)
            % Picture of one plot (PNG, PDF or SVG).
            [fn, fp] = uiputfile({'*.png', 'PNG image (*.png)'; ...
                '*.pdf', 'PDF file (*.pdf)'; '*.svg', 'SVG file (*.svg)'}, ...
                'Save picture of the plot', fullfile(app.startDir(), 'plot.png'));
            figure(app.fig);
            if isequal(fn, 0), return; end
            app.lastDir = fp;
            [~, ~, ext] = fileparts(fn);
            if any(strcmpi(ext, {'.pdf', '.svg'}))
                exportgraphics(ax, fullfile(fp, fn), 'ContentType', 'vector');
            else
                exportgraphics(ax, fullfile(fp, fn), 'Resolution', 200);
            end
            app.setStatus(sprintf('Saved %s.', fn));
        end

        function onFigDown(app)
            % A double click on one of the plots on the right resets its
            % view (as in the Python version).
            if ~strcmp(app.fig.SelectionType, 'open'), return; end
            try
                ax = ancestor(app.fig.CurrentObject, 'axes');
            catch
                return;
            end
            if isempty(ax), return; end
            plots = {app.axMeas, app.axRet, app.axRes, app.axTime, ...
                app.axSpec, app.axConv};
            if any(cellfun(@(a) isequal(a, ax), plots))
                app.guard(@() app.resetView(ax));
            end
        end

        function placePlotAxes(~, ax)
            % Plot box of an axes made by plotAxes: panel size minus the
            % margins in the UserData of the panel.
            if isempty(ax) || ~isvalid(ax), return; end
            p = ax.Parent;
            m = p.UserData;
            if numel(m) ~= 4, return; end
            try
                ps = p.InnerPosition;
            catch
                ps = p.Position;
            end
            w = max(ps(3) - m(1) - m(2), 10);
            h = max(ps(4) - m(3) - m(4), 10);
            try
                ax.PositionConstraint = 'innerposition';
            catch
            end
            ax.Units = 'pixels';
            try
                ax.InnerPosition = [m(1) + 1, m(4) + 1, w, h];
            catch
                % releases before R2020a: Position is the outer box
                ax.Position = [1, 1, ps(3), ps(4)];
            end
        end

        function onClose(app)
            app.stopFlag = true;
            delete(app.fig);
        end

        function d = startDir(app)
            d = app.lastDir;
            if isempty(d) || ~isfolder(d)
                d = pwd;
            end
        end

        % =================================================================
        % Data: loading and options
        % =================================================================
        function onLoadTrace(app)
            [fn, fp] = uigetfile( ...
                {'*.csv;*.dat;*.txt', 'Data files (*.csv, *.dat, *.txt)'; ...
                 '*.*', 'All files (*.*)'}, ...
                'Load FROG trace', app.startDir());
            figure(app.fig);
            if isequal(fn, 0), return; end
            app.lastDir = fp;
            app.loadTraceFile(fullfile(fp, fn), true);
        end

        function loadTraceFile(app, fullpath, guessLayout)
            M = FROGAnalyzer.readNumericFile(fullpath);
            if size(M, 1) < 4 || size(M, 2) < 4
                error('FROGAnalyzer:load:tooSmall', ...
                    'The data matrix is too small (at least 4 x 4).');
            end
            if guessLayout
                lay = FROGAnalyzer.guessLayout(M);
                if ~isempty(lay)
                    app.ddLayout.Value = lay;
                end
            end
            if strcmp(app.ddLayout.Value, 'wlrows')
                d  = M(1, 2:end);
                wl = M(2:end, 1).';
                I  = M(2:end, 2:end).';
            else
                d  = M(2:end, 1).';
                wl = M(1, 2:end);
                I  = M(2:end, 2:end);
            end
            okD = isfinite(d);  okW = isfinite(wl);
            if nnz(okD) < 3 || nnz(okW) < 3
                error('FROGAnalyzer:load:noAxes', ...
                    ['The first row or the first column of the file ' ...
                     'holds no numbers.']);
            end
            d = d(okD);  wl = wl(okW);  I = I(okD, okW);
            I(~isfinite(I)) = 0;
            switch app.ddDelayUnit.Value
                case 'ps', d = d * 1e3;
                case 'um', d = d * (2e3 / cLight());
                case 'mm', d = d * (2e6 / cLight());
            end
            if app.cbFlipDelay.Value
                d = -d;
            end
            isFreq = strcmp(app.ddSpecUnit.Value, 'thz');
            if isFreq
                if any(wl <= 0)
                    error('FROGAnalyzer:load:freq', ...
                        'Frequencies must be positive.');
                end
                wl = cLight() ./ (wl * 1e-3);
            elseif any(wl <= 0)
                error('FROGAnalyzer:load:wl', ...
                    ['Wavelengths must be positive. Check "File layout" ' ...
                     'in the Data tab.']);
            end
            [d, id] = unique(d);    I = I(id, :);
            [wl, iw] = unique(wl);  I = I(:, iw);

            app.source    = 'file';
            app.rawFile   = fullpath;
            app.rawDelay  = d;
            app.rawWl     = wl;
            app.rawI      = I;
            app.rawIsFreq = isFreq;
            app.truth     = [];
            [~, nm, ex] = fileparts(fullpath);
            app.lblFile.Text = sprintf('%s%s  (%d delays x %d wavelengths)', ...
                nm, ex, numel(d), numel(wl));
            app.setCropFull();
            msg = app.applyFindTrace();
            app.autoGridFromRaw(true);
            app.regrid();
            app.drawRaw();
            app.setStatus(sprintf('Loaded %s%s. %s', nm, ex, msg));
        end

        function onFileOptionChanged(app)
            if strcmp(app.source, 'file') && ~isempty(app.rawFile)
                app.loadTraceFile(app.rawFile, false);
            end
        end

        function setCropFull(app)
            if isempty(app.rawI), return; end
            app.edCropD1.Value = min(app.rawDelay);
            app.edCropD2.Value = max(app.rawDelay);
            app.setCropW([min(app.rawWl), max(app.rawWl)]);
        end

        function setCropW(app, w)
            % New wavelength range set by the user (typed, dragged, Find
            % trace, reset); the fields show it until the next grid.
            w = sort(w(:).');
            app.cropW = w;
            app.edCropW1.Value = w(1);
            app.edCropW2.Value = w(2);
        end

        function onCropWTyped(app)
            % A value typed into the wavelength range: the two fields as
            % they stand are the new range.
            app.setCropW([app.edCropW1.Value, app.edCropW2.Value]);
            app.onCropChanged();
        end

        function w = usedCropW(app)
            % The part of the set wavelength range that is used: within
            % the data and the frequency window of the grid.
            w = app.cropW;
            if numel(w) ~= 2
                w = sort([app.edCropW1.Value, app.edCropW2.Value]);
            end
            if ~isempty(app.rawWl)
                w = [max(w(1), min(app.rawWl)), min(w(2), max(app.rawWl))];
            end
            fpos = app.fG(app.fG > 0);
            if numel(fpos) >= 2
                w = [max(w(1), cLight() / max(fpos)), ...
                     min(w(2), cLight() / min(fpos))];
            end
        end

        function onResetCrop(app)
            app.setCropFull();
            app.onCropChanged();
        end

        function onCropChanged(app)
            % A new crop range: choose the grid again from the data.
            if ~strcmp(app.source, 'file') || isempty(app.rawI), return; end
            app.autoGridFromRaw(true);
            app.regrid();
            app.drawRaw();
        end

        function onFindTrace(app)
            if ~strcmp(app.source, 'file') || isempty(app.rawI)
                uialert(app.fig, 'Load a trace first.', 'Find trace');
                return;
            end
            msg = app.applyFindTrace();
            app.onCropChanged();
            app.setStatus(msg);
        end

        function msg = applyFindTrace(app)
            % Set the wavelength range to the band found by findTrace;
            % keep the range if nothing is found. Returns a message for
            % the status line.
            r = findTrace(app.rawWl, app.rawI, 6, 0.5);
            if ~r.found
                msg = ['Find trace: no signal that changes with delay ' ...
                    'was found; the full wavelength range is used.'];
                return;
            end
            app.setCropW(r.range);
            msg = sprintf(['Trace found at %.1f - %.1f nm; wavelength ' ...
                'range set to %.1f - %.1f nm.'], r.band(1), r.band(2), ...
                r.range(1), r.range(2));
            if ~isempty(r.others)
                parts = arrayfun(@(k) sprintf('%.0f - %.0f nm', ...
                    r.others(k, 1), r.others(k, 2)), ...
                    1:size(r.others, 1), 'UniformOutput', false);
                msg = [msg ' Weaker signal left out: ' ...
                    strjoin(parts, ', ') '.'];
            end
        end

        function [d, wl, I] = croppedRaw(app)
            d1 = min(app.edCropD1.Value, app.edCropD2.Value);
            d2 = max(app.edCropD1.Value, app.edCropD2.Value);
            % the range set by the user (the fields may show less)
            if numel(app.cropW) == 2
                w1 = app.cropW(1);  w2 = app.cropW(2);
            else
                w1 = min(app.edCropW1.Value, app.edCropW2.Value);
                w2 = max(app.edCropW1.Value, app.edCropW2.Value);
            end
            kd = app.rawDelay >= d1 & app.rawDelay <= d2;
            kw = app.rawWl >= w1 & app.rawWl <= w2;
            if nnz(kd) < 4 || nnz(kw) < 4
                error('FROGAnalyzer:crop', ...
                    ['The crop range holds fewer than 4 delays or ' ...
                     'wavelengths.']);
            end
            d  = app.rawDelay(kd);
            wl = app.rawWl(kw);
            I  = app.rawI(kd, kw);
        end

        function [d, f, If] = rawInFrequency(app)
            % Cropped, background-subtracted raw data on a frequency axis.
            [d, wl, I] = app.croppedRaw();
            I = subtractBackground(I, app.ddBg.Value, ...
                app.edBgEdge.Value, app.edBgConst.Value);
            [f, If] = toFrequency(wl, I, ...
                app.cbJacobian.Value && ~app.rawIsFreq);
        end

        function onLoadSpectrum(app)
            [fn, fp] = uigetfile( ...
                {'*.csv;*.dat;*.txt', 'Data files (*.csv, *.dat, *.txt)'; ...
                 '*.*', 'All files (*.*)'}, ...
                'Load pulse spectrum (wavelength in nm, intensity)', ...
                app.startDir());
            figure(app.fig);
            if isequal(fn, 0), return; end
            app.lastDir = fp;
            M = FROGAnalyzer.readNumericFile(fullfile(fp, fn));
            M = M(all(isfinite(M(:, 1:min(2, end))), 2), :);
            if size(M, 2) < 2 || size(M, 1) < 3
                error('FROGAnalyzer:spectrum', ...
                    ['The spectrum file needs two columns: wavelength ' ...
                     '(nm) and intensity.']);
            end
            [wl, k] = unique(M(:, 1).');
            S = M(k, 2).';
            if any(wl <= 0)
                error('FROGAnalyzer:spectrum', 'Wavelengths must be positive.');
            end
            [S, base] = cleanSpectrum(S, 5, 0.25);
            if ~any(S > 0)
                error('FROGAnalyzer:spectrum', 'The spectrum holds no signal.');
            end
            app.specWl = wl;  app.specI = S;  app.specFile = fullfile(fp, fn);
            app.lblSpec.Text = fn;
            try, app.lblSpec.Tooltip = fn; catch, end
            app.cbSpec.Enable  = 'on';
            app.edSpecW.Enable = 'on';
            nz = find(S > 0);
            msg = sprintf(['Loaded spectrum %s (baseline %.3g subtracted, ' ...
                'signal %.1f - %.1f nm).'], fn, base, wl(nz(1)), wl(nz(end)));
            if strcmp(geomInfo(app.ddGeom.Value), 'shg')
                app.cbMargCorr.Value = true;
                app.syncPrepControls();
                msg = [msg ' Frequency-marginal correction switched on ' ...
                    '(Grid tab).'];
            end
            if ~isempty(app.Tbase)
                app.finalizeGrid(true);
            end
            app.setStatus(msg);
        end

        function onClearSpectrum(app)
            if isempty(app.specWl), return; end
            app.specWl = [];  app.specI = [];  app.specFile = '';
            app.lblSpec.Text = 'none';
            try, app.lblSpec.Tooltip = ''; catch, end
            app.cbSpec.Value   = false;
            app.cbSpec.Enable  = 'off';
            app.edSpecW.Enable = 'off';
            app.cbMargCorr.Value = false;
            app.syncPrepControls();
            if ~isempty(app.Tbase)
                app.finalizeGrid(true);
            else
                app.drawAll();
            end
            app.setStatus(['Spectrum removed; frequency-marginal correction ' ...
                'and spectral constraint switched off.']);
        end

        function amp = spectrumAmp(app, N, dt)
            % Square root of the loaded spectrum (per unit frequency) on
            % the frequency grid of the field.
            f = app.fundamentalCarrier() + freqAxis(N, dt);
            fS = cLight() ./ app.specWl;
            SS = app.specI .* app.specWl.^2 / cLight();
            [fS, o] = sort(fS);
            Sg = interp1(fS, SS(o), f, 'linear', 0);
            amp = sqrt(max(Sg, 0));
            if ~any(amp > 0)
                error('FROGAnalyzer:spectrum', ...
                    ['The loaded spectrum does not overlap the frequency ' ...
                     'range of the grid. Check the trace center (Grid tab).']);
            end
        end

        function opt = retrievalOptions(app)
            % Options of the algorithms, with the spectral constraint if
            % it is switched on.
            opt = copraOptions();
            if app.cbSpec.Value && ~isempty(app.specWl)
                opt.specAmp = app.spectrumAmp(app.N, app.dt);
                opt.specWeight = app.edSpecW.Value;
            end
        end

        function onLoadReference(app)
            [fn, fp] = uigetfile( ...
                {'*.txt;*.csv;*.dat', 'Data files (*.txt, *.csv, *.dat)'; ...
                 '*.*', 'All files (*.*)'}, ...
                'Load reference pulse (time in fs, intensity, phase in rad)', ...
                app.startDir());
            figure(app.fig);
            if isequal(fn, 0), return; end
            app.lastDir = fp;
            M = FROGAnalyzer.readNumericFile(fullfile(fp, fn));
            if size(M, 2) < 3 || size(M, 1) < 3
                error('FROGAnalyzer:reference', ...
                    ['The reference file needs three columns: time ' ...
                     '(fs), intensity and phase (rad).']);
            end
            M = M(isfinite(M(:, 1)) & isfinite(M(:, 2)), :);
            [t, k] = unique(M(:, 1).');
            app.refT   = t;
            app.refI   = max(M(k, 2).', 0);
            ph = M(k, 3).';  ph(~isfinite(ph)) = 0;
            app.refPhi = ph;
            app.refFile = fullfile(fp, fn);
            app.lblRef.Text = fn;
            app.ddRefSrc.Value = 'file';
            app.onReferenceChanged();
        end

        function onReferenceChanged(app)
            if app.isXfrog()
                app.clearResult();
                app.drawAll();
            end
        end

        function tf = isXfrog(app)
            tf = strcmp(geomInfo(app.ddGeom.Value), 'x');
        end

        function Eref = referenceField(app, N, dt)
            % Reference pulse of an XFROG measurement on the grid; empty
            % for the other geometries.
            Eref = [];
            if ~app.isXfrog(), return; end
            t = timeAxis(N, dt);
            if strcmp(app.ddRefSrc.Value, 'file')
                if isempty(app.refT)
                    error('FROGAnalyzer:reference', ...
                        ['XFROG needs a reference pulse: load one in ' ...
                         'the Data tab or choose the Gaussian reference.']);
                end
                amp = interp1(app.refT, sqrt(app.refI), t, 'linear', 0);
                ph  = interp1(app.refT, app.refPhi, t, 'linear', 0);
                Eref = amp .* exp(-1i * ph);
            else
                p = defaultPulse();
                p.fwhm_tl = app.edRefFwhm.Value;
                p.gdd     = app.edRefGdd.Value;
                Eref = makePulse(N, dt, p);
            end
            if max(abs(Eref)) == 0
                error('FROGAnalyzer:reference', ...
                    'The reference pulse is zero on the time grid.');
            end
        end

        function f0 = fundamentalCarrier(app)
            % Carrier frequency (1/fs) of the pulse from the center
            % frequency of the trace grid.
            geom = app.ddGeom.Value;
            [~, ~, harm] = geomInfo(geom);
            fref = cLight() / app.edRefWl.Value;
            switch geom
                case 'xsfg', f0 = app.f0sig - fref;
                case 'xdfg', f0 = app.f0sig + fref;
                otherwise,   f0 = app.f0sig / harm;
            end
        end

        function f0s = signalCarrier(app, f0)
            % Center frequency of the trace for a pulse with carrier f0.
            geom = app.ddGeom.Value;
            [~, ~, harm] = geomInfo(geom);
            fref = cLight() / app.edRefWl.Value;
            switch geom
                case 'xsfg', f0s = f0 + fref;
                case 'xdfg', f0s = f0 - fref;
                otherwise,   f0s = f0 * harm;
            end
        end

        function onGeometryChanged(app)
            if app.isXfrog()
                app.cbCenter.Value = false;
            else
                app.cbCenter.Value = true;
            end
            if ~isempty(app.Tbase)
                app.finalizeGrid(true);
            else
                app.drawAll();
            end
        end

        % =================================================================
        % Grid
        % =================================================================
        function onPrepChanged(app)
            app.edThr.Enable = ~app.cbAutoThr.Value;
            app.syncPrepControls();
            switch app.source
                case 'file'
                    app.regrid();
                    app.drawRaw();
                case 'sim'
                    app.syncGridControls();
                    app.finalizeGrid(true);
            end
        end

        function syncPrepControls(app)
            % The settings of the marginal correction and of the filters
            % can be changed while these are switched on.
            on = app.cbMargCorr.Value;
            app.edMargLevel.Enable = on;
            app.edMargMax.Enable   = on;
            app.edMedLevel.Enable  = app.cbMedian.Value;
            app.edLpRadius.Enable  = app.cbLowpass.Value;
            app.edCornerD.Enable   = app.cbCorner.Value;
        end

        function onGridSizeChanged(app)
            if strcmp(app.source, 'file')
                app.autoGridFromRaw(false);
            end
            app.onPrepChanged();
        end

        function onAutoGrid(app)
            if ~strcmp(app.source, 'file')
                app.syncGridControls();
                return;
            end
            app.autoGridFromRaw(true);
            app.regrid();
        end

        function syncGridControls(app)
            % Write the grid of the current trace back to the controls.
            if isempty(app.f0sig), return; end
            app.ddN.Value        = sprintf('%d', app.N);
            app.edDt.Value       = app.dt;
            app.edCenterWl.Value = cLight() / app.f0sig;
            if strcmp(app.source, 'sim')
                app.edTau0.Value = 0;
            end
        end

        function autoGridFromRaw(app, chooseN)
            % N (if chooseN), dt, trace center and zero delay from the data.
            [d, f, If] = app.rawInFrequency();
            if max(If(:)) <= 0
                error('FROGAnalyzer:grid', ...
                    'The trace has no positive values after background subtraction.');
            end
            if chooseN
                Nsel = [];
            else
                Nsel = str2double(app.ddN.Value);
            end
            [Nn, dtn, f0, tau0] = autoSetup(d, f, If, Nsel, 1/3, 0.01);
            if Nn > 1024
                [Nn, dtn] = autoSetup(d, f, If, 1024, 1/3, 0.01);
            end
            app.ddN.Value        = sprintf('%d', Nn);
            app.edDt.Value       = dtn;
            app.edCenterWl.Value = cLight() / f0;
            app.edTau0.Value     = tau0;
        end

        function regrid(app)
            % Raw data -> trace on the N x N grid.
            if ~strcmp(app.source, 'file') || isempty(app.rawI), return; end
            [d, f, If] = app.rawInFrequency();
            Nn  = str2double(app.ddN.Value);
            dtn = app.edDt.Value;
            f0  = cLight() / app.edCenterWl.Value;
            [Tb, tg, fg] = resampleToGrid(d, f, If, Nn, dtn, f0, ...
                app.edTau0.Value);
            if max(Tb(:)) <= 0
                error('FROGAnalyzer:grid', ...
                    ['The trace is empty on this grid. Check the time ' ...
                     'step and the trace center (or press Auto grid).']);
            end
            app.N = Nn;  app.dt = dtn;  app.f0sig = f0;
            app.tauG = tg;  app.fG = fg;  app.Tbase = Tb;
            % the Data tab shows the part of the wavelength range in use
            u = app.usedCropW();
            if u(2) > u(1)
                app.edCropW1.Value = u(1);
                app.edCropW2.Value = u(2);
            end
            app.finalizeGrid(true);
        end

        function finalizeGrid(app, clearRes)
            % Marginal correction, cleaning and symmetrization of the
            % grid trace; then redraw.
            app.edThr.Enable = ~app.cbAutoThr.Value;
            if app.cbAutoThr.Value
                % noise of the filtered trace
                app.edThr.Value = min(100 * autoThreshold( ...
                    app.filterTrace(app.Tbase)), 100);
            end
            [app.T, app.margData] = app.cleanGridTrace(app.Tbase);
            if clearRes
                app.clearResult();
            end
            app.updateGridInfo();
            app.drawAll();
        end

        function T = filterTrace(app, T)
            % Noise filters of the Grid tab on a grid trace (rows:
            % delay): median filter of low values, Fourier low-pass
            % filter, corner suppression.
            if app.cbMedian.Value
                T = medianLow(T, app.edMedLevel.Value / 100);
            end
            if app.cbLowpass.Value
                T = lowpassTrace(T, app.edLpRadius.Value);
            end
            if app.cbCorner.Value
                T = cornerSuppress(T, app.edCornerD.Value / 100);
            end
        end

        function [Tb, md] = cleanGridTrace(app, Tb)
            % Base grid trace -> trace for the retrieval: noise filters,
            % marginal correction (SHG), peak 1, negative values,
            % threshold, symmetrization (SHG). md: data of the marginal
            % check.
            Tb = app.filterTrace(Tb);
            base = geomInfo(app.ddGeom.Value);
            md = [];
            if strcmp(base, 'shg') && ~isempty(app.specWl)
                fS = cLight() ./ app.specWl;
                SS = app.specI .* app.specWl.^2 / cLight();
                [marg, ac] = shgMarginal(max(Tb, 0), app.fG, app.f0sig, fS, SS);
                md = struct('marg', marg, 'ac', ac);
                if app.cbMargCorr.Value
                    % corrected only where the marginal is above the set
                    % percentage of its peak; factor between 1/x and x
                    corr = ones(size(marg));
                    k = marg > app.edMargLevel.Value / 100 * max(marg);
                    corr(k) = ac(k) ./ marg(k);
                    fm = max(app.edMargMax.Value, 1);
                    corr = min(max(corr, 1 / fm), fm);
                    Tb = Tb .* corr;
                end
            end
            Tb = cleanTrace(Tb, app.cbClip.Value, app.edThr.Value / 100);
            if app.cbSym.Value && strcmp(base, 'shg')
                Tb = symmetrizeDelay(Tb);
            end
        end

        function updateGridInfo(app)
            if isempty(app.T)
                app.txtInfo.Value = {'No trace.'};
                return;
            end
            Nn = app.N;  dtn = app.dt;
            df = 1 / (Nn * dtn);
            fpos = app.fG(app.fG > 0);
            L = {};
            L{end+1} = sprintf('Grid: %d x %d', Nn, Nn);
            L{end+1} = sprintf('Time / delay window: %.4g fs, step %.4g fs', ...
                Nn * dtn, dtn);
            L{end+1} = sprintf('Frequency window: %.4g THz, step %.4g THz', ...
                1e3 / dtn, 1e3 * df);
            if ~isempty(fpos)
                L{end+1} = sprintf('Signal wavelengths: %.1f - %.1f nm', ...
                    cLight() / max(fpos), cLight() / min(fpos));
            end
            if any(app.fG <= 0)
                L{end+1} = ['Warning: the frequency window reaches zero ' ...
                    'frequency (time step too small).'];
            end
            Tp = max(app.T, 0);
            mt = sum(Tp, 2);  mf = sum(Tp, 1);
            ft = nnz(mt >= 0.01 * max(mt)) / Nn;
            ff = nnz(mf >= 0.01 * max(mf)) / Nn;
            L{end+1} = sprintf(['Trace above 1 %% of its marginals: %.0f %% ' ...
                'of the delay axis, %.0f %% of the frequency axis'], ...
                100 * ft, 100 * ff);
            ef = edgeFraction(Tp);
            L{end+1} = sprintf('Largest value on the border: %.2g %% of the peak', ...
                100 * ef);
            if ef > 0.01
                L{end+1} = ['Warning: the trace is cut off by the grid ' ...
                    '(larger N, or another time step).'];
            end
            if strcmp(app.source, 'file')
                [d, wl] = app.croppedRaw();
                dd = median(diff(d));
                L{end+1} = sprintf(['Data: %d delays (step %.4g fs), %d ' ...
                    'wavelengths (step %.3g nm)'], numel(d), dd, ...
                    numel(wl), median(diff(wl)));
                if dd > 1.5 * dtn
                    L{end+1} = ['Note: the measured delay step is larger ' ...
                        'than dt; the delay axis is interpolated.'];
                end
                span = max(d) - min(d);
                if span < 0.5 * Nn * dtn
                    L{end+1} = ['Note: the measured delays cover less ' ...
                        'than half of the delay window; outside it the ' ...
                        'trace is taken as zero.'];
                end
            else
                L{end+1} = 'Data: simulated trace';
            end
            app.txtInfo.Value = L;
        end

        % =================================================================
        % Retrieval
        % =================================================================
        function onRun(app)
            if app.running, return; end
            if isempty(app.T)
                uialert(app.fig, 'Load or simulate a trace first.', 'No trace');
                return;
            end
            app.runBusy(@() app.runRetrieval([], true));
        end

        function runBusy(app, fcn)
            % Run a long task with Run disabled and Stop enabled.
            app.running  = true;
            app.stopFlag = false;
            app.liveState = struct('mdl', [], 'clock', tic, 'last', -Inf, ...
                'cost', 0, 'start', -Inf, 'hist', [], 'label', '');
            app.btnRun.Enable     = 'off';
            app.btnFitTau0.Enable = 'off';
            app.btnStop.Enable    = 'on';
            % the table holds the numbers of the last result: leave only
            % the grid until the new result is there
            app.fillTable(true);
            try
                fcn();
            catch ME
                app.reportError(ME);
                % the plots may show the run under way: back to the result
                if ~isempty(app.fig) && isvalid(app.fig)
                    app.drawAll();
                end
            end
            app.running = false;
            if ~isempty(app.fig) && isvalid(app.fig)
                app.btnRun.Enable     = 'on';
                app.btnFitTau0.Enable = 'on';
                app.btnStop.Enable    = 'off';
            end
        end

        function onFitZeroDelay(app)
            if app.running, return; end
            base = geomInfo(app.ddGeom.Value);
            if ~strcmp(app.source, 'file')
                uialert(app.fig, ['The zero delay is fitted for a trace ' ...
                    'loaded from a file. A simulated trace has its ' ...
                    'zero delay at zero.'], 'Fit zero delay');
                return;
            end
            if strcmp(base, 'shg')
                uialert(app.fig, ['An SHG-FROG trace is symmetric in ' ...
                    'delay: its zero delay is the center of the trace, ' ...
                    'which "Auto grid" has already set.'], 'Fit zero delay');
                return;
            end
            if strcmp(base, 'x')
                uialert(app.fig, ['For XFROG another zero delay only ' ...
                    'moves the pulse in time relative to the reference.'], ...
                    'Fit zero delay');
                return;
            end
            if isempty(app.Eraw)
                uialert(app.fig, 'Run a retrieval first.', 'Fit zero delay');
                return;
            end
            app.runBusy(@() app.fitZeroDelayRun());
        end

        function fitZeroDelayRun(app)
            % Up to three passes: search for the zero delay with the
            % current field, then retrieve again on the new grid trace.
            geom = app.ddGeom.Value;
            tauFirst = app.edTau0.Value;
            for pass = 1:3
                [d, f, If] = app.rawInFrequency();
                Nn = app.N;  dtn = app.dt;  f0 = app.f0sig;
                makeTrace = @(x) app.cleanGridTrace( ...
                    resampleToGrid(d, f, If, Nn, dtn, f0, x));
                cb = @(k, x, Gk) app.fitCallback(k, x, Gk, pass);
                tauPrev = app.edTau0.Value;
                [tauBest, Ebest] = fitZeroDelay(makeTrace, app.tauG, dtn, ...
                    geom, app.Eraw, tauPrev, 2 * dtn, 7, 60, 0.02 * dtn, ...
                    [], app.retrievalOptions(), cb);
                if isempty(app.fig) || ~isvalid(app.fig), return; end
                app.edTau0.Value = tauBest;
                app.regrid();
                app.runRetrieval(Ebest, false);
                if isempty(app.fig) || ~isvalid(app.fig), return; end
                if app.stopFlag || abs(tauBest - tauPrev) < 0.05 * dtn
                    break;
                end
            end
            app.setStatus(sprintf(['Zero delay: %.4g fs (before: %.4g fs). ' ...
                'FROG error G = %.4g.'], app.edTau0.Value, tauFirst, app.G));
        end

        function stop = fitCallback(app, k, x, Gk, pass)
            if isempty(app.fig) || ~isvalid(app.fig)
                stop = true;
                return;
            end
            app.lblRun.Text = sprintf(['Zero delay, pass %d, step %d:  ' ...
                '%.4g fs,  G = %.3g'], pass, k, x, Gk);
            drawnow;
            stop = app.stopFlag;
        end

        function onStop(app)
            app.stopFlag = true;
        end

        function runRetrieval(app, E0, allowTwin)
            % E0: field to start from, or [] for the choice of the
            % Retrieve tab (new guesses, or the current result).
            % allowTwin: second run from the time-reversed result, if
            % that is switched on in the Retrieve tab.
            geom  = app.ddGeom.Value;
            algo  = app.ddAlgo.Value;
            nIter = round(app.edIter.Value);
            nSt   = round(app.edStarts.Value);
            nTr   = round(app.edTrial.Value);
            Eref  = app.referenceField(app.N, app.dt);
            opt   = app.retrievalOptions();
            Tm    = app.T;
            tau   = app.tauG;
            t0    = tic;

            if isempty(E0) && app.cbContinue.Value && numel(app.Eraw) == app.N
                E0 = app.Eraw;
            end
            if numel(E0) ~= app.N
                E0 = [];
            end
            if isempty(E0)
                kinds = startKinds(nSt, ~isempty(opt.specAmp));
                if numel(kinds) == 1
                    E0 = initialGuess(Tm, tau, app.dt, kinds{1}, opt.specAmp);
                else
                    bestG = Inf;
                    for k = 1:numel(kinds)
                        if app.stopFlag, break; end
                        Ek = initialGuess(Tm, tau, app.dt, kinds{k}, opt.specAmp);
                        lbl = sprintf('Guess %d of %d, iteration', k, numel(kinds));
                        cb = @(it, Gk, Ecur, st) app.iterCallback(it, Gk, ...
                            Ecur, st, nTr, lbl, false);
                        rk = runAlgo(Tm, tau, app.dt, geom, algo, Ek, nTr, ...
                            Eref, opt, cb, true);
                        if rk.G < bestG
                            bestG = rk.G;  E0 = rk.E;
                        end
                    end
                    if isempty(E0)
                        E0 = initialGuess(Tm, tau, app.dt, 'gauss', []);
                    end
                end
            end
            if app.stopFlag
                nIter = 0;
            end
            cb = @(it, Gk, Ecur, st) app.iterCallback(it, Gk, Ecur, st, ...
                nIter, 'Iteration', true);
            res = runAlgo(Tm, tau, app.dt, geom, algo, E0, nIter, Eref, ...
                opt, cb, false);
            if isempty(app.fig) || ~isvalid(app.fig), return; end
            nDone = numel(res.history) - 1;
            if allowTwin && app.cbTwin.Value && ~app.stopFlag && nIter > 0 ...
                    && any(strcmp(geomInfo(geom), {'pg', 'sd', 'thg'}))
                % PG, TG, SD, THG: the time-reversed pulse gives a
                % similar trace; try it and keep the better one
                cb = @(it, Gk, Ecur, st) app.iterCallback(it, Gk, Ecur, st, ...
                    nIter, 'Time-reversed start, iteration', false);
                res2 = runAlgo(Tm, tau, app.dt, geom, algo, ...
                    timeReverse(res.E), nIter, Eref, opt, cb, false);
                if isempty(app.fig) || ~isvalid(app.fig), return; end
                nDone = nDone + numel(res2.history) - 1;
                if res2.G < res.G
                    res = res2;
                end
            end

            app.Eraw = res.E;
            app.G    = res.G;
            app.mu   = res.mu;
            app.Tret = res.T;
            app.hist = res.history;
            app.allowReversal = true;
            app.postProcess();
            app.drawAll();
            if app.stopFlag
                word = 'Stopped';
            else
                word = 'Done';
            end
            app.lblRun.Text = sprintf('%s: G = %.3g  (%d iterations, %.1f s)', ...
                word, app.G, nDone, toc(t0));
            msg = sprintf('Retrieval finished: FROG error G = %.4g.', app.G);
            base = geomInfo(geom);
            if strcmp(app.source, 'file') && ~any(strcmp(base, {'shg', 'x'}))
                msg = [msg ' For this geometry "Fit zero delay" refines ' ...
                    'the zero of the delay axis.'];
            end
            app.setStatus(msg);
        end

        function stop = iterCallback(app, it, Gk, Ecur, stage, nTot, label, ~)
            % Called by the algorithms after every iteration (Gk and
            % Ecur: the best so far). Shows the iteration and, if "Show
            % the run live" is on, the retrieved trace, the difference,
            % the pulse, the spectrum and the convergence a few times a
            % second.
            if isempty(app.fig) || ~isvalid(app.fig)
                stop = true;
                return;
            end
            lv = app.liveState;
            if ~isstruct(lv)
                lv = struct('mdl', [], 'clock', tic, 'last', -Inf, ...
                    'cost', 0, 'start', -Inf, 'hist', [], 'label', '');
            end
            newRun = ~strcmp(label, lv.label) || it <= 1;
            if newRun
                % a new run (guess, main run, time-reversed start, or a
                % pass of the zero-delay fit, after which the grid
                % changes): new history and forward model
                lv.label = label;
                lv.hist = [];
                lv.mdl = [];
            end
            lv.hist(end + 1) = Gk;
            shown = false;
            if newRun || mod(it, 5) == 0 || it == nTot
                app.lblRun.Text = sprintf('%s %d of %d:  G = %.3g  (%s)', ...
                    label, it, nTot, Gk, stage);
                shown = true;
            end
            if app.cbLive.Value && ~isempty(Ecur)
                % A picture at most every LiveInterval (start to start),
                % and after each picture a pause that keeps the pictures
                % below LiveShare of the run time: with LiveShare = 0.5
                % the pause is as long as the picture took (but never
                % longer than LiveMaxPause, after a picture that had to
                % set up new axes). The plots keep their lines and
                % images and get new values only; drawnow limitrate does
                % not wait for the screen (it shows at most 20 pictures a
                % second and skips one while the previous is still being
                % drawn) and still handles Stop.
                tNow = toc(lv.clock);
                rest = min(lv.cost * (1 - app.LiveShare) / app.LiveShare, ...
                    app.LiveMaxPause);
                if tNow - lv.start >= app.LiveInterval && tNow - lv.last >= rest
                    lv.start = tNow;
                    lv = app.drawLiveFrame(Ecur, lv, nTot);
                    drawnow limitrate;
                    lv.last = toc(lv.clock);
                    lv.cost = lv.last - tNow;
                    shown = false;
                end
            end
            app.liveState = lv;
            if shown
                drawnow limitrate;
            end
            stop = app.stopFlag;
        end

        function clearResult(app)
            app.Eraw = [];  app.E = [];  app.G = NaN;  app.mu = NaN;
            app.Tret = [];  app.hist = [];  app.params = [];
            app.fieldErr = NaN;
            if ~isempty(app.lblRun) && isvalid(app.lblRun)
                app.lblRun.Text = '';
            end
        end

        function postProcess(app)
            % Displayed field (trivial ambiguities removed) and its
            % characteristic numbers.
            if isempty(app.Eraw)
                app.E = [];  app.params = [];  app.fieldErr = NaN;
                return;
            end
            isShg = strcmp(geomInfo(app.ddGeom.Value), 'shg');
            if ~isempty(app.truth) && numel(app.truth) == numel(app.Eraw)
                [err, Ea] = fieldError(app.Eraw, app.truth, app.dt, ...
                    isShg && app.allowReversal);
                app.E = Ea;
                app.fieldErr = err;
            else
                app.E = normalizeField(app.Eraw, app.dt, app.cbCenter.Value);
                app.fieldErr = NaN;
            end
            f0 = app.fundamentalCarrier();
            app.params = pulseParams(app.E, app.dt, f0, ...
                max(app.edPhaseThr.Value, 0.01) / 100, 4);
        end

        function onDisplayOptionChanged(app)
            app.postProcess();
            app.drawAll();
        end

        function onReverseTime(app)
            if isempty(app.Eraw), return; end
            if ~strcmp(geomInfo(app.ddGeom.Value), 'shg')
                uialert(app.fig, ['Only SHG-FROG has the ambiguity of ' ...
                    'the direction of time.'], 'Reverse time');
                return;
            end
            app.Eraw = timeReverse(app.Eraw);
            app.allowReversal = false;
            app.postProcess();
            app.drawAll();
        end

        % =================================================================
        % Simulator
        % =================================================================
        function p = simPulseSpec(app)
            p = defaultPulse();
            p.fwhm_tl  = app.edSimFwhm.Value;
            p.shape    = app.ddSimShape.Value;
            p.gdd      = app.edSimGdd.Value;
            p.tod      = app.edSimTod.Value;
            p.fod      = app.edSimFod.Value;
            p.spm      = app.edSimSpm.Value;
            p.dblAmp   = app.edSimDblAmp.Value;
            p.dblSep   = app.edSimDblSep.Value;
            p.dblPhase = app.edSimDblPhase.Value;
        end

        function onSimulate(app)
            geom = app.ddGeom.Value;
            Nn   = str2double(app.ddSimN.Value);
            p    = app.simPulseSpec();
            f0   = cLight() / app.edSimWl.Value;
            if app.cbSimAutoDt.Value
                % time step for which the trace fills the delay and the
                % frequency axis equally
                dtn = p.fwhm_tl / 6;
                for k = 1:5
                    Ek = makePulse(Nn, dtn, p);
                    Tk = simulateTrace(Ek, dtn, geom, timeAxis(Nn, dtn), ...
                        app.referenceField(Nn, dtn), 0, 0);
                    [~, dtn] = autoGrid(timeAxis(Nn, dtn), ...
                        freqAxis(Nn, dtn), Tk, Nn, 1/3, 0.01);
                end
                app.edSimDt.Value = dtn;
            else
                dtn = app.edSimDt.Value;
            end
            Et   = makePulse(Nn, dtn, p);
            tau  = timeAxis(Nn, dtn);
            Eref = app.referenceField(Nn, dtn);
            Ts = simulateTrace(Et, dtn, geom, tau, Eref, ...
                app.edSimNoiseAdd.Value / 100, app.edSimNoiseMult.Value / 100);
            f0s = app.signalCarrier(f0);
            if f0s <= 0
                error('FROGAnalyzer:sim', ...
                    ['The signal frequency is not positive. Check the ' ...
                     'wavelengths of pulse and reference.']);
            end
            app.source = 'sim';
            app.rawFile = '';  app.rawI = [];  app.rawDelay = [];  app.rawWl = [];
            app.lblFile.Text = 'Simulated trace';
            app.N = Nn;  app.dt = dtn;  app.f0sig = f0s;
            app.tauG = tau;
            app.fG = f0s + freqAxis(Nn, dtn);
            app.Tbase = Ts;
            app.truth = Et;
            app.syncGridControls();
            app.finalizeGrid(true);
            app.drawRaw();
            ef = edgeFraction(max(app.T, 0));
            if ef > 0.01 && app.edSimNoiseAdd.Value == 0
                app.setStatus(sprintf(['Simulated trace: %.1f %% of the ' ...
                    'peak on the border of the grid - use a larger N.'], ...
                    100 * ef));
            else
                app.setStatus(sprintf(['Simulated %s trace, %d x %d, ' ...
                    'dt = %.4g fs.'], upper(geom), Nn, Nn, dtn));
            end
        end

        function onSaveSimulated(app)
            if isempty(app.Tbase)
                uialert(app.fig, 'Generate or load a trace first.', 'No trace');
                return;
            end
            [fn, fp] = uiputfile({'*.csv', 'CSV file (*.csv)'}, ...
                'Save trace as data file', ...
                fullfile(app.startDir(), 'frog_trace.csv'));
            figure(app.fig);
            if isequal(fn, 0), return; end
            app.lastDir = fp;
            [wl, Iw] = traceToWavelength(max(app.Tbase, 0), app.fG, 512, 1e-4);
            % rows = wavelengths, columns = delays
            M = [0, app.tauG; wl(:), Iw.'];
            writematrix(M, fullfile(fp, fn));
            app.setStatus(sprintf('Saved %s.', fn));
        end

        % =================================================================
        % Drawing
        % =================================================================
        function drawAll(app)
            if isempty(app.fig) || ~isvalid(app.fig), return; end
            app.drawTraces();
            app.drawTime(app.E, true);
            app.drawSpectrum(app.E, true);
            app.drawConvergence(app.hist);
            app.drawMarginal();
            app.fillTable(false);
            app.alignPlots();
            drawnow limitrate;
        end

        function alignPlots(app)
            % The plot boxes on the right keep common margins, so that
            % they line up; the margins grow, for all plots alike, when
            % the tick labels, axis labels or titles of a plot need more
            % room than PlotMargins (long numbers would push the label
            % of an axis off the picture).
            axs = {app.axMeas, app.axRet, app.axRes, app.axTime, ...
                app.axSpec, app.axConv};
            m = app.PlotMargins;
            mc = app.ConvMargins;
            for k = 1:numel(axs)
                ax = axs{k};
                if isempty(ax) || ~isvalid(ax), continue; end
                try
                    n = ceil(app.labelRoom(ax));
                catch
                    continue;
                end
                m(1:2) = max(m(1:2), n(1:2));
                if k < 6
                    m(3:4) = max(m(3:4), n(3:4));
                else
                    mc = max(mc, n(3:4));
                end
            end
            for k = 1:numel(axs)
                ax = axs{k};
                if isempty(ax) || ~isvalid(ax), continue; end
                if k < 6
                    ax.Parent.UserData = m;
                else
                    ax.Parent.UserData = [m(1:2), mc];
                end
                app.placePlotAxes(ax);
                app.plotChrome(ax);
            end
        end

        function m = labelRoom(~, ax)
            % Room (pixels: left, right, top, bottom) that the tick
            % labels, axis labels and title of an axes need around its
            % plot box, estimated from the texts (textWidth).
            fs = ax.FontSize;
            if strcmpi(ax.FontUnits, 'points'), fs = fs * 96 / 72; end
            lab = fs * ax.LabelFontSizeMultiplier;
            m = [0 0 0 0];
            ya = ax.YAxis;
            hasExp = false;
            for k = 1:min(numel(ya), 2)
                w = textWidth(ya(k).TickLabels) * fs + 7;
                if ~isempty(ya(k).Label.String)
                    w = w + 1.2 * lab + 4;
                end
                m(k) = w + 2;
                try
                    hasExp = hasExp || (strcmp(ya(k).Scale, 'linear') ...
                        && ya(k).Exponent ~= 0);
                catch
                end
            end
            if numel(ya) == 1 && strcmp(ax.YAxisLocation, 'right')
                m([1 2]) = m([2 1]);
            end
            top = 4;
            if ~isempty(ax.Title.String)
                top = 1.35 * fs * ax.TitleFontSizeMultiplier + 7;
            end
            if hasExp
                top = top + fs;
            end
            m(3) = top;
            m(4) = 1.15 * fs + 5;
            if ~isempty(ax.XLabel.String)
                m(4) = m(4) + 1.2 * lab + 4;
            end
        end

        function lv = drawLiveFrame(app, Ecur, lv, nTot)
            % One picture of the run under way: retrieved trace,
            % difference, pulse, spectrum and convergence of the best
            % field so far.
            if isempty(app.T) || numel(Ecur) ~= app.N, return; end
            if isempty(lv.mdl)
                lv.mdl = modelSetup(app.N, app.dt, app.tauG, ...
                    app.ddGeom.Value, app.referenceField(app.N, app.dt));
            end
            [~, ~, ~, Tc, Gc, muc] = evalField(lv.mdl, Ecur(:).', app.T);
            [xl, yl] = app.traceLimits();
            ch = false(1, 5);
            ch(1) = app.liveTrace(app.axRet, muc * Tc, false, xl, yl, ...
                sprintf('Retrieved trace (G = %.3g)', Gc));
            ch(2) = app.liveTrace(app.axRes, app.T - muc * Tc, true, ...
                xl, yl, 'Measured - retrieved');
            En = normalizeField(Ecur(:).', app.dt, app.cbCenter.Value);
            ch(3) = app.liveCurves(app.axTime, En, 'time');
            ch(4) = app.liveCurves(app.axSpec, En, 'spec');
            ch(5) = app.liveConvergence(lv.hist, nTot);
            if any(ch)
                % new axes or ranges: the labels may need other margins
                app.alignPlots();
            end
        end

        function changed = liveCurves(app, ax, En, kind)
            % Pulse (kind 'time') or spectrum ('spec') of the run under
            % way: the curves get the new values; the ranges of the
            % axes change only when the curves leave them (with some
            % room, so that this is rare). The plot is drawn once.
            % changed: new axes or new ranges.
            changed = false;
            if strcmp(kind, 'time')
                [x, y, ph, xr, xmin] = app.pulseCurves(En);
            else
                [x, y, ph, xr, xmin] = app.liveSpectrum(En);
            end
            if isempty(x), return; end
            p = ph(isfinite(ph));
            u = ax.UserData;
            if isstruct(u) && isfield(u, 'live') && isvalid(u.hI) ...
                    && isvalid(u.hP) && numel(u.hI.XData) == numel(x)
                u.hI.YData = y(:).';
                u.hP.YData = ph(:).';
                if ~isempty(xr) && ~rangeOk(ax.XLim, xr, xmin)
                    ax.XLim = liveRange(xr, xmin, [min(x), max(x)]);
                    changed = true;
                end
                if ~isempty(p) && ~rangeOk(ax.YAxis(2).Limits, ...
                        [min(p), max(p)], 2)
                    ax.YAxis(2).Limits = liveRange([min(p), max(p)], 2, []);
                    changed = true;
                end
                return;
            end
            changed = true;
            if strcmp(kind, 'time')
                app.drawTime(En, false);
            else
                app.drawSpectrum(En, false);
            end
            u = ax.UserData;
            if ~isstruct(u) || ~isfield(u, 'hI'), return; end
            if ~isempty(xr)
                ax.XLim = liveRange(xr, xmin, [min(x), max(x)]);
            end
            if ~isempty(p)
                ax.YAxis(2).Limits = liveRange([min(p), max(p)], 2, []);
            end
            u.live = true;
            ax.UserData = u;
        end

        function [x, S, ph, xr, xmin] = liveSpectrum(app, En)
            % Curves of the spectrum plot, its range ([] if none) and the
            % smallest width of that range.
            x = [];  S = [];  ph = [];  xr = [];  xmin = 0;
            f = app.fundamentalCarrier() + freqAxis(numel(En), app.dt);
            ok = f > 0;
            if nnz(ok) < 3, return; end
            [x, S, ph] = app.spectrumCurves(En, f, ok, app.useWavelength(), ...
                app.edPhaseThr.Value / 100);
            xr = specRange(x, S);
            xmin = (max(x) - min(x)) / 50;
        end

        function changed = liveConvergence(app, h, nTot)
            % Lowest G so far of the run under way; the line gets the new
            % values and the ranges change only when it leaves them.
            % changed: new axes or new ranges.
            changed = false;
            if numel(h) < 2, return; end
            best = cummin(h(:).');
            if ~(min(best) > 0)
                app.drawConvergence(h);
                changed = true;
                return;
            end
            it = 0:numel(best) - 1;
            ax = app.axConv;
            u = ax.UserData;
            if isstruct(u) && isfield(u, 'hC') && isvalid(u.hC)
                % a new run (shorter history) or a line outside the axes
                % gets new ranges
                newRun = numel(best) < numel(u.hC.XData);
                set(u.hC, 'XData', it, 'YData', best);
                if newRun || min(best) < ax.YLim(1) || max(best) > ax.YLim(2) ...
                        || it(end) > ax.XLim(2)
                    ax.XLim = [0, max([nTot - 1, it(end), 1])];
                    ax.YLim = [min(best) / 4, max(best) * 1.5];
                    changed = true;
                end
                return;
            end
            changed = true;
            app.resetAxes(ax);
            hC = semilogy(ax, it, best, '-', 'Color', [0.00 0.35 0.70], ...
                'LineWidth', 1.3);
            title(ax, 'Convergence (best G so far)');
            xlabel(ax, 'Iteration');
            ylabel(ax, 'FROG error G');
            ax.YGrid = 'on';
            ax.Box = 'on';
            ax.XLim = [0, max([nTot - 1, it(end), 1])];
            ax.YLim = [min(best) / 4, max(best) * 1.5];
            ax.UserData = struct('hC', hC);
            app.plotChrome(ax);
        end

        function changed = liveTrace(app, ax, Tin, isDiff, xl, yl, ttl)
            % Show a trace; if the axes already holds an image of a
            % trace, only its values are replaced (fast). changed: the
            % axes were drawn anew.
            h = [];
            if isstruct(ax.UserData) && isfield(ax.UserData, 'img')
                h = ax.UserData.img;
            end
            C = [];
            if ~isempty(h) && isvalid(h)
                [D, crange] = app.traceDisplay(Tin, isDiff);
                if app.useWavelength()
                    C = D(:, app.fG > 0).';
                else
                    C = D.';
                end
                if ~isequal(size(C), size(h.CData)), C = []; end
            end
            changed = isempty(C);
            if changed
                app.resetAxes(ax);
                app.showTrace(ax, Tin, isDiff, xl, yl);
                title(ax, ttl);
            else
                h.CData = C;
                ax.CLim = crange;
                ax.Title.String = ttl;
            end
        end

        function cm = traceColormap(~)
            try
                cm = turbo(256);
            catch
                cm = jet(256);
            end
        end

        function tf = useWavelength(app)
            tf = strcmp(app.ddSpecAxis.Value, 'wl');
        end

        function g = perNmWeight(app)
            % Factor per grid frequency (row) that turns intensity per
            % unit frequency into intensity per unit wavelength
            % (c / lambda^2 = f^2 / c), scaled so that the measured trace
            % keeps its peak 1. Zero where the frequency is not positive.
            fa = app.fG(:).';
            g = zeros(size(fa));
            ok = fa > 0;
            g(ok) = fa(ok).^2 / cLight();
            if ~isempty(app.T)
                k = max(max(app.T .* g));
                if k > 0, g = g * (max(app.T(:)) / k); end
            end
        end

        function [xl, yl] = traceLimits(app)
            % Plot range of the traces. Delay: where the trace is above
            % 0.2 % of its delay marginal, with a margin. Spectral axis:
            % for measured data the wavelength range set in the Data tab
            % (the part of it that holds data and lies on the grid); for
            % a simulated trace, where the trace is above 0.2 % of its
            % frequency marginal, with a margin.
            Tp = max(app.T, 0);
            mt = sum(Tp, 2).';  mf = sum(Tp, 1);
            it = find(mt >= 2e-3 * max(mt));
            jf = find(mf >= 2e-3 * max(mf));
            Nn = app.N;
            i1 = max(it(1) - round(0.04 * Nn) - 1, 1);
            i2 = min(it(end) + round(0.04 * Nn) + 1, Nn);
            j1 = max(jf(1) - round(0.04 * Nn) - 1, 1);
            j2 = min(jf(end) + round(0.04 * Nn) + 1, Nn);
            xl = [app.tauG(i1), app.tauG(i2)];
            fa = app.fG(j1:j2);
            fa = fa(fa > 0);
            if strcmp(app.source, 'file') && ~isempty(app.rawWl) ...
                    && nnz(app.fG > 0) >= 2
                u = app.usedCropW();
                if u(2) > u(1)
                    fa = cLight() ./ [u(2), u(1)];
                end
            end
            if isempty(fa)
                yl = [];
            elseif app.useWavelength()
                yl = [cLight() / max(fa), cLight() / min(fa)];
            else
                yl = [min(fa), max(fa)] * 1e3;
            end
        end

        function drawTraces(app)
            axs = {app.axMeas, app.axRet, app.axRes};
            ttl = {'Measured trace', 'Retrieved trace', ...
                   'Measured - retrieved'};
            for k = 1:3
                app.resetAxes(axs{k});
                title(axs{k}, ttl{k});
                xlabel(axs{k}, 'Delay (fs)');
                axs{k}.Box = 'on';
            end
            if isempty(app.T), return; end
            [xl, yl] = app.traceLimits();
            app.showTrace(app.axMeas, app.T, false, xl, yl);
            title(app.axMeas, sprintf('Measured trace (%d x %d)', app.N, app.N));
            if ~isempty(app.Tret)
                app.showTrace(app.axRet, app.mu * app.Tret, false, xl, yl);
                title(app.axRet, sprintf('Retrieved trace (G = %.3g)', app.G));
                app.showTrace(app.axRes, app.T - app.mu * app.Tret, true, xl, yl);
                title(app.axRes, 'Measured - retrieved');
            end
        end

        function [D, crange] = traceDisplay(app, Tin, isDiff)
            % Values and color range of a trace image (scale of the
            % Display options; differences on a symmetric range). On a
            % wavelength axis the trace is shown as intensity per unit
            % wavelength, scaled so that the measured trace has peak 1.
            if app.useWavelength()
                Tin = Tin .* app.perNmWeight();
            end
            if isDiff
                D = Tin;
                cl = max(abs(D(:)));
                if ~(cl > 0), cl = 1; end
                crange = [-cl, cl];
            else
                switch app.ddScale.Value
                    case 'sqrt'
                        D = sqrt(max(Tin, 0));
                        crange = [0, 1];
                    case 'log'
                        D = log10(max(Tin, 1e-3));
                        crange = [-3, 0];
                    otherwise
                        D = Tin;
                        crange = [0, 1];
                end
            end
        end

        function showTrace(app, ax, Tin, isDiff, xl, yl)
            % Image of a grid trace (rows: delay) against delay and
            % wavelength or frequency.
            fa = app.fG;
            ok = fa > 0;
            [D, crange] = app.traceDisplay(Tin, isDiff);
            if isDiff
                cm = FROGAnalyzer.divergingMap();
            else
                cm = app.traceColormap();
            end
            if app.useWavelength()
                wl = cLight() ./ fa(ok);
                hs = pcolor(ax, app.tauG, wl, D(:, ok).');
                hs.EdgeColor = 'none';
                ylabel(ax, 'Signal wavelength (nm)');
            else
                hs = imagesc(ax, app.tauG, fa * 1e3, D.');
                ax.YDir = 'normal';
                ylabel(ax, 'Signal frequency (THz)');
            end
            ax.UserData = struct('img', hs);
            xlabel(ax, 'Delay (fs)');
            colormap(ax, cm);
            caxis(ax, crange);
            ax.Box = 'on';
            ax.Layer = 'top';
            if ~isempty(xl) && xl(2) > xl(1), xlim(ax, xl); end
            if ~isempty(yl) && yl(2) > yl(1), ylim(ax, yl); end
            % (pcolor and imagesc reset the axes, toolbar and menu too)
            app.plotChrome(ax);
        end

        function drawRaw(app)
            ax = app.axRaw;
            if isempty(ax) || ~isvalid(ax), return; end
            app.resetAxes(ax);
            ax.Box = 'on';
            if isempty(app.rawI)
                title(ax, 'Data as loaded');
                xlabel(ax, 'Delay (fs)');
                ylabel(ax, 'Wavelength (nm)');
                return;
            end
            [D, crange] = rawDisplay(app.rawI, app.ddRawScale.Value);
            hImg = imagesc(ax, app.rawDelay, app.rawWl, D.');
            ax.YDir = 'normal';
            colormap(ax, app.traceColormap());
            if ~isempty(crange)
                caxis(ax, crange);
            end
            hold(ax, 'on');
            d1 = app.edCropD1.Value;  d2 = app.edCropD2.Value;
            w1 = app.edCropW1.Value;  w2 = app.edCropW2.Value;
            plot(ax, [d1 d2 d2 d1 d1], [w1 w1 w2 w2 w1], 'w--', ...
                'LineWidth', 1.2, 'HitTest', 'off', 'PickableParts', 'none');
            % The selection band is made once, here, and only moved
            % during a selection. Creating graphics objects during a drag
            % can re-attach the default interactions of the axes, which
            % then swallow the mouse-up: the drag got stuck and leftover
            % lines piled up.
            app.hDragBand = plot(ax, NaN, NaN, '-', 'Color', [1 1 1], ...
                'LineWidth', 1.8, 'HitTest', 'off', 'PickableParts', 'none', ...
                'Tag', 'FROGDragBand');
            hold(ax, 'off');
            xlim(ax, [min(app.rawDelay), max(app.rawDelay)]);
            ylim(ax, [min(app.rawWl), max(app.rawWl)]);
            title(ax, 'Raw data - drag or click twice to crop');
            xlabel(ax, 'Delay (fs)');
            ylabel(ax, 'Wavelength (nm)');
            % Clicks go to the axes only; the image passes them through.
            hImg.HitTest = 'off';
            hImg.PickableParts = 'none';
            ax.ButtonDownFcn = @(~,ev) app.onRawDown(ev);
            % Strip the default interactions (datatips, zoom, pan) after
            % all content is in place, so that only our ButtonDownFcn
            % acts on a click and the mouse-up reaches the figure.
            try, disableDefaultInteractivity(ax); catch, end
            try, ax.Toolbar.Visible = 'off'; catch, end
            try, ax.Interactions = []; catch, end
            app.dragRaw = false;
        end

        function onRawDown(app, ev)
            % Mouse-down on the image of the raw data. A wavelength range
            % is selected by dragging up or down, or by two clicks; the
            % second click also ends a drag whose mouse-up was lost.
            if isempty(app.rawI) || app.running, return; end
            y = app.rawPointY(ev);
            if app.dragRaw
                app.dragY1 = y;
                app.finishRawSelection();
                return;
            end
            % Set the flag first: a quick mouse-up that is handled during
            % a later drawnow must find it set.
            app.dragRaw = true;
            app.dragY0 = y;
            app.dragY1 = y;
            app.showDragBand();
            app.setStatus(['Drag to the other edge of the wavelength range, ' ...
                'or release and click it (Esc cancels).']);
        end

        function y = rawPointY(app, ev)
            % Wavelength of a click on the raw image, within the data.
            y = NaN;
            try
                y = ev.IntersectionPoint(2);
            catch
            end
            if ~isfinite(y)
                cp = app.axRaw.CurrentPoint;
                y = cp(1, 2);
            end
            y = min(max(y, min(app.rawWl)), max(app.rawWl));
        end

        function onRawMotion(app)
            if ~app.dragRaw, return; end
            % If the pointer has left the window, the mouse-up may never
            % arrive: end the selection here.
            if ~app.mouseInsideFigure(app.fig)
                app.cancelRawSelection();
                return;
            end
            cp = app.axRaw.CurrentPoint;
            if isempty(cp), return; end
            app.dragY1 = min(max(cp(1, 2), min(app.rawWl)), max(app.rawWl));
            app.showDragBand();
            drawnow limitrate;
        end

        function onRawUp(app)
            if ~app.dragRaw, return; end
            if abs(app.dragY1 - app.dragY0) >= app.minCropSpan()
                app.finishRawSelection();          % end of a drag
            else
                % A click: the band follows the mouse until the second
                % click.
                app.setStatus(['Click the other edge of the wavelength ' ...
                    'range (Esc cancels).']);
            end
        end

        function finishRawSelection(app)
            app.dragRaw = false;
            app.hideDragBand();
            w = sort([app.dragY0, app.dragY1]);
            if ~(w(2) - w(1) >= app.minCropSpan())
                app.setStatus(['Selection too narrow; the wavelength range ' ...
                    'is unchanged.']);
                return;
            end
            app.setCropW(w);
            app.guard(@() app.onCropChanged());
            app.setStatus(sprintf('Wavelength range set to %.1f - %.1f nm.', ...
                w(1), w(2)));
        end

        function cancelRawSelection(app)
            if ~app.dragRaw, return; end
            app.dragRaw = false;
            app.hideDragBand();
            app.setStatus('Selection cancelled.');
        end

        function s = minCropSpan(app)
            % Smallest wavelength range of a selection: 5 pixels.
            s = 5 * median(diff(app.rawWl));
        end

        function showDragBand(app)
            h = app.hDragBand;
            if isempty(h) || ~isvalid(h), return; end
            x = [min(app.rawDelay), max(app.rawDelay)];
            y0 = app.dragY0;
            y1 = app.dragY1;
            set(h, 'XData', x([1 2 2 1 1]), 'YData', [y0 y0 y1 y1 y0]);
        end

        function hideDragBand(app)
            h = app.hDragBand;
            if isempty(h) || ~isvalid(h), return; end
            set(h, 'XData', NaN, 'YData', NaN);
        end

        function onKeyPress(app, ev)
            % Esc cancels a selection on the raw image.
            if ~app.dragRaw, return; end
            try
                k = ev.Key;
            catch
                return;
            end
            if strcmp(k, 'escape')
                app.cancelRawSelection();
            end
        end

        function inside = mouseInsideFigure(~, figHandle)
            % True when the pointer is inside the window (screen pixels;
            % figure.CurrentPoint can freeze when the pointer leaves).
            inside = false;
            if isempty(figHandle) || ~isvalid(figHandle), return; end
            try
                mp = get(groot, 'PointerLocation');
                po = figHandle.Position;
                inside = mp(1) >= po(1) && mp(1) <= po(1) + po(3) && ...
                         mp(2) >= po(2) && mp(2) <= po(2) + po(4);
            catch
                inside = false;
            end
        end

        function drawTime(app, Ein, withTruth)
            ax = app.axTime;
            app.resetAxes(ax);
            ax.Box = 'on';
            title(ax, 'Pulse in time');
            xlabel(ax, 'Time (fs)');
            if isempty(Ein), return; end
            [t, In, ph] = app.pulseCurves(Ein);
            if isempty(t), return; end
            I  = abs(Ein).^2;
            pk = max(I);
            thr = app.edPhaseThr.Value / 100;
            cI = [0.00 0.35 0.70];  cP = [0.80 0.30 0.10];
            hasTruth = withTruth && ~isempty(app.truth) && ...
                numel(app.truth) == numel(Ein);

            yyaxis(ax, 'left');
            hI = plot(ax, t, In, '-', 'Color', cI, 'LineWidth', 1.5);
            if hasTruth
                It = abs(app.truth).^2;
                hold(ax, 'on');
                plot(ax, t, It / max(It), '--', 'Color', [0 0 0], ...
                    'LineWidth', 1);
                hold(ax, 'off');
            end
            ylabel(ax, 'Intensity (norm.)');
            ylim(ax, [0, 1.05]);
            ax.YColor = cI;

            yyaxis(ax, 'right');
            hP = plot(ax, t, ph, '-', 'Color', cP, 'LineWidth', 1.2);
            if hasTruth
                It = abs(app.truth).^2;
                pt = unwrapFromPeak(-angle(app.truth), It);
                pt(It < thr * max(It)) = NaN;
                hold(ax, 'on');
                plot(ax, t, pt, '--', 'Color', [0.35 0.35 0.35], ...
                    'LineWidth', 1);
                hold(ax, 'off');
            end
            ylabel(ax, 'Phase (rad)');
            ax.YColor = cP;

            k = find(I >= 1e-3 * pk);
            if hasTruth
                k = union(k, find(abs(app.truth).^2 >= 1e-3 * max(abs(app.truth).^2)));
            end
            if ~isempty(k)
                span = t(k(end)) - t(k(1));
                x1 = max(t(k(1)) - 0.15 * span - app.dt, t(1));
                x2 = min(t(k(end)) + 0.15 * span + app.dt, t(end));
                if x2 > x1, xlim(ax, [x1, x2]); end
            end
            w = fwhmOf(t, I);
            if withTruth && isfinite(w)
                title(ax, sprintf('Pulse in time (FWHM %.4g fs)', w));
            end
            xlabel(ax, 'Time (fs)');
            % the lines, for the live display of a run
            ax.UserData = struct('hI', hI, 'hP', hP);
        end

        function [t, In, ph, xr, xmin] = pulseCurves(app, Ein)
            % Time axis, intensity (peak 1), phase (NaN where the
            % intensity is below the threshold), the time range to show
            % ([] if none) and the smallest width of that range.
            t = timeAxis(numel(Ein), app.dt);
            I = abs(Ein).^2;
            pk = max(I);
            xr = [];  xmin = 8 * app.dt;
            if ~(pk > 0)
                t = [];  In = [];  ph = [];
                return;
            end
            In = I / pk;
            ph = unwrapFromPeak(-angle(Ein), I);
            ph(I < app.edPhaseThr.Value / 100 * pk) = NaN;
            k = find(I >= 1e-3 * pk);
            if ~isempty(k)
                span = t(k(end)) - t(k(1));
                x1 = max(t(k(1)) - 0.15 * span - app.dt, t(1));
                x2 = min(t(k(end)) + 0.15 * span + app.dt, t(end));
                if x2 > x1, xr = [x1, x2]; end
            end
        end

        function drawSpectrum(app, Ein, withTruth)
            ax = app.axSpec;
            app.resetAxes(ax);
            ax.Box = 'on';
            title(ax, 'Spectrum');
            useWl = app.useWavelength();
            if useWl
                xlabel(ax, 'Wavelength (nm)');
            else
                xlabel(ax, 'Frequency (THz)');
            end
            if isempty(Ein), return; end
            f0 = app.fundamentalCarrier();
            f  = f0 + freqAxis(numel(Ein), app.dt);
            ok = f > 0;
            if nnz(ok) < 3
                title(ax, 'Spectrum (carrier frequency not positive)');
                return;
            end
            thr = app.edPhaseThr.Value / 100;
            cI = [0.00 0.35 0.70];  cP = [0.80 0.30 0.10];
            [x, S, ph] = app.spectrumCurves(Ein, f, ok, useWl, thr);
            hasTruth = withTruth && ~isempty(app.truth) && ...
                numel(app.truth) == numel(Ein);

            yyaxis(ax, 'left');
            hI = plot(ax, x, S, '-', 'Color', cI, 'LineWidth', 1.5);
            hold(ax, 'on');
            if hasTruth
                [xt, St] = app.spectrumCurves(app.truth, f, ok, useWl, thr);
                plot(ax, xt, St, '--', 'Color', [0 0 0], 'LineWidth', 1);
            end
            if ~isempty(app.specWl)
                if useWl
                    plot(ax, app.specWl, app.specI / max(app.specI), ':', ...
                        'Color', [0.1 0.55 0.1], 'LineWidth', 1.5);
                else
                    Sf = app.specI .* app.specWl.^2;
                    plot(ax, 1e3 * cLight() ./ app.specWl, Sf / max(Sf), ':', ...
                        'Color', [0.1 0.55 0.1], 'LineWidth', 1.5);
                end
            end
            hold(ax, 'off');
            ylabel(ax, 'Spectral intensity (norm.)');
            ylim(ax, [0, 1.05]);
            ax.YColor = cI;

            yyaxis(ax, 'right');
            hP = plot(ax, x, ph, '-', 'Color', cP, 'LineWidth', 1.2);
            if hasTruth
                [xt, ~, pt] = app.spectrumCurves(app.truth, f, ok, useWl, thr);
                hold(ax, 'on');
                plot(ax, xt, pt, '--', 'Color', [0.35 0.35 0.35], ...
                    'LineWidth', 1);
                hold(ax, 'off');
            end
            ylabel(ax, 'Spectral phase (rad)');
            ax.YColor = cP;

            xr = specRange(x, S);
            if ~isempty(xr), xlim(ax, xr); end
            if ~isempty(app.specWl)
                title(ax, 'Spectrum (dotted: measured spectrum)');
            end
            % the lines, for the live display of a run
            ax.UserData = struct('hI', hI, 'hP', hP);
        end

        function [x, S, ph] = spectrumCurves(~, Ein, f, ok, useWl, thr)
            % Spectral intensity (per nm or per THz, peak 1) and phase of
            % a field against wavelength or frequency.
            Ef = ftc(Ein);
            Sf = abs(Ef).^2;
            ph = unwrapFromPeak(-angle(Ef), Sf);
            ph(Sf < thr * max(Sf)) = NaN;
            if useWl
                x = cLight() ./ f(ok);
                S = Sf(ok) .* f(ok).^2;
            else
                x = f(ok) * 1e3;
                S = Sf(ok);
            end
            ph = ph(ok);
            if max(S) > 0, S = S / max(S); end
        end

        function drawConvergence(app, h)
            % Lowest G reached so far, of the result (h = app.hist) or
            % of the run under way (live).
            ax = app.axConv;
            app.resetAxes(ax);
            ax.Box = 'on';
            title(ax, 'Convergence');
            xlabel(ax, 'Iteration');
            ylabel(ax, 'FROG error G');
            if numel(h) < 2, return; end
            % The global stage of COPRA does not lower G at every step,
            % and the result is the best field found: plot the lowest G
            % reached so far (it ends at the G of the result).
            best = cummin(h(:).');
            it = 0:numel(best) - 1;
            lo = min(best);  hi = max(best);
            if lo > 0 && hi / lo >= 10
                semilogy(ax, it, best, '-', ...
                    'Color', [0.00 0.35 0.70], 'LineWidth', 1.3);
                ylabel(ax, 'FROG error G');
            else
                % less than a decade: linear axis with the common factor
                % in the axis label, and at least +-3 % around the
                % values, so that the tick labels stay short (a narrow
                % range gave labels like 0.015428, which needed wide
                % margins for all plots)
                e = 0;
                if hi > 0, e = floor(log10(hi)); end
                if e >= -1 && e <= 2, e = 0; end
                y = best / 10^e;
                plot(ax, it, y, '-', 'Color', [0.00 0.35 0.70], ...
                    'LineWidth', 1.3);
                c = 0.5 * (max(y) + min(y));
                half = max(0.55 * (max(y) - min(y)), 0.03 * abs(c));
                if half > 0, ylim(ax, c + half * [-1, 1]); end
                try
                    ax.YAxis.Exponent = 0;
                catch
                end
                if e ~= 0
                    ylabel(ax, sprintf('FROG error G (\\times10^{%d})', e));
                else
                    ylabel(ax, 'FROG error G');
                end
            end
            title(ax, 'Convergence (best G so far)');
            xlabel(ax, 'Iteration');
            ax.YGrid = 'on';
            xlim(ax, [0, numel(h) - 1]);
            app.plotChrome(ax);
        end

        function drawMarginal(app)
            ax = app.axMarg;
            if isempty(ax) || ~isvalid(ax), return; end
            app.resetAxes(ax);
            ax.Box = 'on';
            title(ax, 'Frequency marginal of the trace');
            if isempty(app.T), return; end
            fa = app.fG;
            ok = fa > 0;
            m = sum(max(app.T, 0), 1);
            g = ones(size(m));
            if app.useWavelength()
                % per unit wavelength, as the trace images
                g = app.perNmWeight();
                m = m .* g;
            end
            if max(m) > 0, m = m / max(m); end
            if app.useWavelength()
                x = cLight() ./ fa(ok);
                xlabel(ax, 'Signal wavelength (nm)');
            else
                x = fa(ok) * 1e3;
                xlabel(ax, 'Signal frequency (THz)');
            end
            plot(ax, x, m(ok), '-', 'Color', [0.00 0.35 0.70], ...
                'LineWidth', 1.5);
            if ~isempty(app.margData)
                a = app.margData.ac(:).' .* g;
                if max(a) > 0, a = a / max(a); end
                hold(ax, 'on');
                plot(ax, x, a(ok), '--', 'Color', [0.80 0.30 0.10], ...
                    'LineWidth', 1.3);
                hold(ax, 'off');
                legend(ax, {'Trace', 'Spectrum autoconvolution'}, ...
                    'Location', 'best');
                title(ax, 'Frequency marginal check (SHG)');
            end
            k = find(m(ok) >= 2e-3);
            if numel(k) > 1
                xa = min(x(k));  xb = max(x(k));
                if xb > xa
                    xlim(ax, [xa - 0.15 * (xb - xa), xb + 0.15 * (xb - xa)]);
                end
            end
            if app.useWavelength()
                xlabel(ax, 'Signal wavelength (nm)');
            else
                xlabel(ax, 'Signal frequency (THz)');
            end
            ylabel(ax, 'Marginal (norm.)');
        end

        function rows = resultRows(app)
            % Table of results as an n x 2 cell array of text.
            rows = cell(0, 2);
            if isempty(app.T), return; end
            items = app.ddGeom.Items;
            rows(end+1, :) = {'Geometry', ...
                items{strcmp(app.ddGeom.ItemsData, app.ddGeom.Value)}};
            rows(end+1, :) = {'Grid', sprintf('%d x %d, dt = %.4g fs', ...
                app.N, app.N, app.dt)};
            if isempty(app.E) || isempty(app.params), return; end
            p = app.params;
            rows(end+1, :) = {'FROG error G', sprintf('%.4g', app.G)};
            rows(end+1, :) = {'Duration (FWHM)', sprintf('%.4g fs', p.fwhm_t)};
            rows(end+1, :) = {'Transform limit (FWHM)', ...
                sprintf('%.4g fs', p.fwhm_tl)};
            rows(end+1, :) = {'Center wavelength', ...
                sprintf('%.5g nm', p.wl_center)};
            rows(end+1, :) = {'Spectral width (FWHM)', ...
                sprintf('%.4g nm  (%.4g THz)', p.fwhm_wl, 1e3 * p.fwhm_f)};
            rows(end+1, :) = {'Time-bandwidth product', sprintf('%.3f', p.tbp)};
            rows(end+1, :) = {'GDD', sprintf('%+.4g fs^2', p.gdd)};
            rows(end+1, :) = {'TOD', sprintf('%+.4g fs^3', p.tod)};
            rows(end+1, :) = {'FOD', sprintf('%+.4g fs^4', p.fod)};
            if isfinite(app.fieldErr)
                rows(end+1, :) = {'Field error (true pulse)', ...
                    sprintf('%.3g', app.fieldErr)};
            end
        end

        function fillTable(app, gridOnly)
            % Results table; the geometry is left out (it is shown at
            % the top of the window) and units get real superscripts.
            % The exported summary keeps all rows in plain ASCII.
            % gridOnly: only the grid row (during a run).
            if isempty(app.tblRes) || ~isvalid(app.tblRes), return; end
            rows = app.resultRows();
            rows = rows(~strcmp(rows(:, 1), 'Geometry'), :);
            if gridOnly && size(rows, 1) > 1
                rows = rows(1, :);
            end
            app.tblRes.Data = FROGAnalyzer.uiText(rows);
        end

        % =================================================================
        % Export
        % =================================================================
        function onExport(app)
            if isempty(app.E)
                uialert(app.fig, 'Run a retrieval first.', 'No result');
                return;
            end
            [fn, fp] = uiputfile({'*.txt', 'Text files (*.txt)'}, ...
                'Export results (base name of the files)', ...
                fullfile(app.startDir(), 'frog_result.txt'));
            figure(app.fig);
            if isequal(fn, 0), return; end
            app.lastDir = fp;
            [~, base] = fileparts(fn);
            base = fullfile(fp, base);

            Nn = app.N;
            t  = timeAxis(Nn, app.dt);
            I  = abs(app.E).^2;
            ph = unwrapFromPeak(-angle(app.E), I);
            FROGAnalyzer.writeTable([base '_time.txt'], ...
                {'time_fs', 'intensity', 'phase_rad', 'real', 'imag'}, ...
                [t(:), I(:) / max(I), ph(:), real(app.E(:)), imag(app.E(:))], ...
                app.headerLines());

            f0 = app.fundamentalCarrier();
            f  = f0 + freqAxis(Nn, app.dt);
            Ef = ftc(app.E);
            Sf = abs(Ef).^2;
            ps = unwrapFromPeak(-angle(Ef), Sf);
            wl = NaN(size(f));
            wl(f > 0) = cLight() ./ f(f > 0);
            FROGAnalyzer.writeTable([base '_spectrum.txt'], ...
                {'frequency_THz', 'wavelength_nm', 'intensity_per_THz', ...
                 'phase_rad'}, ...
                [1e3 * f(:), wl(:), Sf(:) / max(Sf), ps(:)], ...
                app.headerLines());

            % The traces follow "Spectral axis": signal frequency (THz),
            % or signal wavelength (nm) with intensity per unit
            % wavelength.
            useWl = app.useWavelength();
            [xs, Tm, note] = traceForExport(app.fG, app.T, useWl);
            [~, Tr] = traceForExport(app.fG, app.mu * app.Tret, useWl);
            hdr = [app.headerLines(), {note}];
            FROGAnalyzer.writeTable([base '_trace_measured.txt'], {}, ...
                [NaN, app.tauG; xs(:), Tm.'], hdr);
            FROGAnalyzer.writeTable([base '_trace_retrieved.txt'], {}, ...
                [NaN, app.tauG; xs(:), Tr.'], hdr);

            fid = fopen([base '_summary.txt'], 'w');
            if fid < 0
                error('FROGAnalyzer:export', 'Cannot write %s_summary.txt.', base);
            end
            closer = onCleanup(@() fclose(fid));
            hl = app.headerLines();
            for k = 1:numel(hl)
                fprintf(fid, '%s\n', hl{k});
            end
            rows = app.resultRows();
            for k = 1:size(rows, 1)
                fprintf(fid, '%-34s %s\n', [rows{k, 1} ':'], rows{k, 2});
            end
            fprintf(fid, '%-34s %s\n', 'Phase convention:', ...
                'E(t) = sqrt(I) exp(-i phi), E(w) = sqrt(S) exp(-i varphi)');
            clear closer;
            app.setStatus(sprintf('Exported %s_*.txt (5 files).', base));
        end

        function hl = headerLines(app)
            src = app.rawFile;
            if isempty(src), src = 'simulated trace'; end
            hl = {sprintf('FROGAnalyzer v%s, %s', app.Version, ...
                    datestr(now, 'yyyy-mm-dd HH:MM:SS')), ...
                  sprintf('source: %s', src), ...
                  sprintf('geometry: %s, grid %d x %d, dt = %.6g fs, G = %.4g', ...
                    app.ddGeom.Value, app.N, app.N, app.dt, app.G)};
        end

        function onSavePicture(app)
            [fn, fp] = uiputfile({'*.png', 'PNG image (*.png)'; ...
                '*.pdf', 'PDF file (*.pdf)'}, 'Save picture of the window', ...
                fullfile(app.startDir(), 'frog_result.png'));
            figure(app.fig);
            if isequal(fn, 0), return; end
            app.lastDir = fp;
            exportapp(app.fig, fullfile(fp, fn));
            app.setStatus(sprintf('Saved %s.', fn));
        end
    end

    % =====================================================================
    % Static helpers and command-line interface
    % =====================================================================
    methods (Static)
        function place(h, row, col)
            % Put a component into a grid layout cell (or span).
            h.Layout.Row    = row;
            h.Layout.Column = col;
        end

        function s = uiText(s)
            %UITEXT  Superscript markup -> Unicode, for UI components
            %   without an interpreter (labels, dropdown items, table
            %   cells): 'fs^2' -> 'fs' + superscript 2, also ^3 and ^4.
            %   The characters are built with char(), so this file stays
            %   plain ASCII. Accepts a char vector or a cell array.
            if iscell(s)
                for k = 1:numel(s)
                    s{k} = FROGAnalyzer.uiText(s{k});
                end
                return;
            end
            if ~ischar(s), return; end
            s = strrep(s, '^2', char(178));
            s = strrep(s, '^3', char(179));
            s = strrep(s, '^4', char(8308));
        end

        function cm = divergingMap()
            % Blue - white - red.
            n = 128;
            a = linspace(0, 1, n).';
            lo = [a, a, ones(n, 1)];
            hi = [ones(n, 1), flipud(a), flipud(a)];
            cm = [lo; hi];
        end

        function M = readNumericFile(fullpath)
            % Numeric matrix from a text file; lines starting with % are
            % comments.
            try
                M = readmatrix(fullpath, 'FileType', 'text', ...
                    'CommentStyle', '%');
            catch
                M = readmatrix(fullpath);
            end
            if isempty(M) || ~isnumeric(M)
                error('FROGAnalyzer:read', 'No numbers found in %s.', fullpath);
            end
            % rows and columns that hold no number at all
            M = M(any(isfinite(M), 2), :);
            M = M(:, any(isfinite(M), 1));
        end

        function lay = guessLayout(M)
            % 'wlrows' (first column = wavelengths), 'delayrows' or ''
            % if the file does not tell. Wavelengths are positive and do
            % not come close to zero (170-900 nm: ratio 0.19); delays
            % usually cross zero or start near it.
            r = M(1, 2:end);    r = r(isfinite(r));
            c = M(2:end, 1);    c = c(isfinite(c));
            lay = '';
            if isempty(r) || isempty(c), return; end
            looksWl = @(v) all(v > 0) && min(v) > 0.1 * max(v);
            if looksWl(c) && ~looksWl(r)
                lay = 'wlrows';
            elseif looksWl(r) && ~looksWl(c)
                lay = 'delayrows';
            end
        end

        function writeTable(fullpath, names, M, headerLines)
            % Text file: comment lines (%), a line of column names, and
            % the matrix, tab separated.
            fid = fopen(fullpath, 'w');
            if fid < 0
                error('FROGAnalyzer:export', 'Cannot write %s.', fullpath);
            end
            closer = onCleanup(@() fclose(fid));
            for k = 1:numel(headerLines)
                fprintf(fid, '%% %s\n', headerLines{k});
            end
            if ~isempty(names)
                fprintf(fid, '%% %s\n', strjoin(names, sprintf('\t')));
            end
            fmt = [repmat('%.8g\t', 1, size(M, 2) - 1), '%.8g\n'];
            fprintf(fid, fmt, M.');
            clear closer;
        end

        function res = retrieve(T, tau, dt, geom, varargin)
            %RETRIEVE  Pulse retrieval without the GUI.
            %   res = FROGAnalyzer.retrieve(T, tau, dt, geom, ...)
            %   T    : M x N trace (rows: delays tau in fs; columns: the
            %          N frequencies (n - N/2) / (N dt) around the center
            %          of the trace)
            %   geom : 'shg','pg','tg1','tg2','sd','thg','xsfg','xdfg','xpg'
            %   Name-value pairs: 'Algorithm' ('copra' | 'pcgpa'),
            %   'Iterations' (300), 'Starts' (6), 'Trial' (20),
            %   'Eref' (reference field, XFROG), 'E0' (initial field),
            %   'TwinCheck' (true: second run from the time-reversed
            %   result for PG, TG, SD, THG), 'Spectrum' (square root of
            %   the measured spectrum on the frequency grid of the field:
            %   spectral constraint), 'SpectrumWeight' (0.5).
            %   res has the fields E (1 x N field), G (FROG error), mu,
            %   T (retrieved trace) and history.
            ip = inputParser;
            ip.addParameter('Algorithm', 'copra');
            ip.addParameter('Iterations', 300);
            ip.addParameter('Starts', 6);
            ip.addParameter('Trial', 20);
            ip.addParameter('Eref', []);
            ip.addParameter('E0', []);
            ip.addParameter('TwinCheck', true);
            ip.addParameter('Spectrum', []);
            ip.addParameter('SpectrumWeight', 0.5);
            ip.parse(varargin{:});
            o = ip.Results;
            opt = copraOptions();
            opt.specAmp = o.Spectrum(:).';
            opt.specWeight = o.SpectrumWeight;
            res = retrieveField(T, tau, dt, geom, lower(o.Algorithm), ...
                o.Iterations, o.Starts, o.Trial, o.E0, o.Eref, ...
                opt, o.TwinCheck);
        end

        function [E, t] = pulse(N, dt, varargin)
            %PULSE  Test pulse on the centered time grid.
            %   [E, t] = FROGAnalyzer.pulse(N, dt, 'fwhm_tl', 30, 'gdd', 300)
            %   Parameters: fwhm_tl, shape ('gauss' | 'sech2'), gdd, tod,
            %   fod, spm, dblAmp, dblSep, dblPhase.
            p = defaultPulse();
            for k = 1:2:numel(varargin) - 1
                if ~isfield(p, varargin{k})
                    error('FROGAnalyzer:pulse', 'Unknown parameter %s.', ...
                        varargin{k});
                end
                p.(varargin{k}) = varargin{k + 1};
            end
            E = makePulse(N, dt, p);
            t = timeAxis(N, dt);
        end

        function [T, tau, f] = frogTrace(E, dt, geom, Eref)
            %FROGTRACE  Noise-free FROG trace of the field E (N x N grid).
            %   [T, tau, f] = FROGAnalyzer.frogTrace(E, dt, geom)
            %   [T, tau, f] = FROGAnalyzer.frogTrace(E, dt, geom, Eref)
            if nargin < 4, Eref = []; end
            N = numel(E);
            tau = timeAxis(N, dt);
            f = freqAxis(N, dt);
            T = simulateTrace(E(:).', dt, geom, tau, Eref, 0, 0);
        end

        function ok = selfTest()
            %SELFTEST  Compare the numerical core with reference values.
            %   The reference values come from the Python implementation
            %   of the same algorithms, which was validated against
            %   simulated pulses. Prints one line for each check.
            ok = runSelfTest();
        end
    end
end

% =========================================================================
% Local functions: numerical core (no GUI). The Python package "frog"
% holds the same functions under the names given in brackets.
% =========================================================================
function c = cLight()
% Speed of light in nm/fs.
c = 299.792458;
end

function X = ftc(x)
% Centered FFT along the rows.  [ft]
X = fftshift(fft(ifftshift(x, 2), [], 2), 2);
end

function x = iftc(X)
% Centered inverse FFT along the rows.  [ift]
x = fftshift(ifft(ifftshift(X, 2), [], 2), 2);
end

function w = textWidth(c)
% Width of the widest of the texts c (tick labels), in units of the font
% size: digits, letters and signs 0.58, '.', ',', ':' and spaces 0.3; TeX
% superscripts (^{...}) at 0.7 of that, a TeX command as one letter.
if ischar(c) || isstring(c)
    c = cellstr(c);
end
w = 0;
for k = 1:numel(c)
    s = char(c{k});
    sup = regexp(s, '\^\{([^}]*)\}', 'tokens');
    base = regexprep(s, '\^\{[^}]*\}', '');
    base = regexprep(base, '\\[a-zA-Z]+', 'x');
    v = glyphWidth(base);
    for j = 1:numel(sup)
        v = v + 0.7 * glyphWidth(sup{j}{1});
    end
    w = max(w, v);
end
end

function v = glyphWidth(s)
s = s(~ismember(s, '{}'));
narrow = sum(ismember(s, '.,: '));
v = 0.58 * (numel(s) - narrow) + 0.3 * narrow;
end

function r = liveRange(r, minSpan, lim)
% Range shown in a live plot: r = [a, b] with 20 % room on each side, so
% that small changes need no new axes (clipped to lim, if not empty).
span = max(r(2) - r(1), minSpan);
m = 0.5 * (r(1) + r(2));
r = m + 0.7 * span * [-1, 1];
if ~isempty(lim)
    r = [max(r(1), lim(1)), min(r(2), lim(2))];
end
end

function tf = rangeOk(cur, r, minSpan)
% True if the shown range cur holds r = [a, b] and is not much wider.
tf = cur(1) <= r(1) && r(2) <= cur(2) && ...
    (cur(2) - cur(1)) <= 3 * max(r(2) - r(1), minSpan);
end

function r = specRange(x, S)
% Range of a spectrum plot: where S >= 2e-3, with 20 % on each side.
r = [];
k = find(S >= 2e-3);
if isempty(k), return; end
xa = min(x(k));
xb = max(x(k));
if xb > xa
    r = [xa - 0.2 * (xb - xa), xb + 0.2 * (xb - xa)];
end
end

function t = timeAxis(N, dt)
t = ((0:N-1) - floor(N / 2)) * dt;
end

function f = freqAxis(N, dt)
f = ((0:N-1) - floor(N / 2)) / (N * dt);
end

function [base, sgn, harm] = geomInfo(geom)
% Base nonlinearity, sign of the delay and harmonic order of the signal.
switch geom
    case 'shg',  base = 'shg';  sgn = 1;   harm = 2;
    case 'pg',   base = 'pg';   sgn = 1;   harm = 1;
    case 'tg1',  base = 'pg';   sgn = -1;  harm = 1;
    case 'tg2',  base = 'sd';   sgn = 1;   harm = 1;
    case 'sd',   base = 'sd';   sgn = 1;   harm = 1;
    case 'thg',  base = 'thg';  sgn = 1;   harm = 3;
    case {'xsfg', 'xdfg', 'xpg'}
        base = 'x';  sgn = 1;  harm = 1;
    otherwise
        error('FROGAnalyzer:geometry', 'Unknown geometry: %s', geom);
end
end

function g = gateFromReference(Eref, geom)
% Gate function of an XFROG measurement.
switch geom
    case 'xsfg', g = Eref;
    case 'xdfg', g = conj(Eref);
    case 'xpg',  g = complex(abs(Eref).^2);
    otherwise
        error('FROGAnalyzer:geometry', 'Not an XFROG geometry: %s', geom);
end
end

function mdl = modelSetup(N, dt, tau, geom, Eref)
% Forward model of one geometry.  [FrogModel]
[mdl.base, sgn, mdl.harm] = geomInfo(geom);
mdl.N = N;
mdl.dt = dt;
mdl.geom = geom;
mdl.tau = sgn * tau(:);
mdl.M = numel(mdl.tau);
mdl.f = freqAxis(N, dt);
mdl.ph = exp(-2i * pi * (mdl.tau * mdl.f));      % M x N delay operator
mdl.G = [];
if strcmp(mdl.base, 'x')
    if isempty(Eref)
        error('FROGAnalyzer:reference', 'XFROG needs a reference pulse.');
    end
    g = gateFromReference(Eref(:).', geom);
    mdl.G = iftc(ftc(g) .* mdl.ph);
end
end

function [S, B] = signalField(mdl, E, rows)
% Signal field S_m(t) and delayed field B_m(t) = E(t - tau_m) (the gate
% for XFROG) for the delays in rows (indices or ':').
if strcmp(mdl.base, 'x')
    B = mdl.G(rows, :);
else
    B = iftc(ftc(E) .* mdl.ph(rows, :));
end
switch mdl.base
    case {'shg', 'x'}
        S = E .* B;
    case 'pg'
        S = E .* abs(B).^2;
    case 'sd'
        S = E.^2 .* conj(B);
    case 'thg'
        S = E.^2 .* B;
end
end

function y = adjDelay(mdl, X, rows)
% sum_m D(-tau_m) X_m : adjoint of the delay operator, summed over rows.
y = iftc(sum(ftc(X) .* conj(mdl.ph(rows, :)), 1));
end

function g = gradZ(mdl, E, B, dS, rows)
% Gradient 2 dZ/dE* of Z = sum |S' - S(E)|^2, with dS = S' - S.  [grad_z]
Ec = conj(E);
switch mdl.base
    case 'x'
        g = sum(conj(B) .* dS, 1);
    case 'shg'
        g = sum(conj(B) .* dS, 1) + adjDelay(mdl, Ec .* dS, rows);
    case 'pg'
        g = sum(abs(B).^2 .* dS, 1) ...
            + adjDelay(mdl, 2 * B .* real(Ec .* dS), rows);
    case 'sd'
        g = sum(2 * Ec .* B .* dS, 1) ...
            + adjDelay(mdl, E.^2 .* conj(dS), rows);
    case 'thg'
        g = sum(2 * Ec .* conj(B) .* dS, 1) ...
            + adjDelay(mdl, Ec.^2 .* dS, rows);
end
g = -2 * g;
end

function [G, mu, r] = frogError(Tmeas, T)
% FROG error G = sqrt(mean((Tmeas - mu T)^2)) / max(Tmeas), the scale
% factor mu and the sum of squared residuals r.  [frog_error]
den = sum(T(:).^2);
if den > 0
    mu = sum(Tmeas(:) .* T(:)) / den;
else
    mu = 1;
end
r = sum((Tmeas(:) - mu * T(:)).^2);
G = sqrt(r / numel(Tmeas)) / max(Tmeas(:));
end

function Sp = projectMag(Sf, amp)
% Replace the magnitude of the signal spectrum by amp, keep its phase.
mag = abs(Sf);
u = complex(ones(size(Sf)));
k = mag > 0;
u(k) = Sf(k) ./ mag(k);
Sp = iftc(u .* amp);
end

function E = fixAlias(E, base)
% Discrete-grid alias of the harmonic geometries: for SHG (THG) the
% fields E(t_n) exp(2 pi i k n / h), h = 2 (3), give the same trace, so
% the spectrum may come out shifted by N / h points. Returns the member
% of this family whose spectrum sits at the center of the grid.
switch base
    case 'shg', h = 2;
    case 'thg', h = 3;
    otherwise,  return;
end
N = numel(E);
n = (0:N-1) - floor(N / 2);
wgt = cos(2 * pi * n / N);
best = E;
score = -Inf;
for k = 0:h-1
    Ek = E .* exp(-2i * pi * k * n / h);
    sc = sum(abs(ftc(Ek)).^2 .* wgt);
    if sc > score
        best = Ek;
        score = sc;
    end
end
E = best;
end

function [S, B, Sf, T, G, mu, r] = evalField(mdl, E, Tmeas)
[S, B] = signalField(mdl, E, ':');
Sf = ftc(S);
T = abs(Sf).^2;
[G, mu, r] = frogError(Tmeas, T);
end

function opt = copraOptions()
% Options of the algorithms; specAmp = [] switches the spectral
% constraint off.
opt = struct('alpha', 0.25, 'patience', 5, 'mode', 'auto', 'shuffle', true, ...
    'specAmp', [], 'specWeight', 1);
end

function E = applySpectrum(E, amp, weight)
% Spectral constraint: the spectral amplitude |E~| is replaced by
% (1 - weight) |E~| + weight x amp (amp scaled to the energy of E); the
% spectral phase is kept. amp = sqrt(measured spectrum) on the grid.
% [apply_spectrum]
if isempty(amp) || weight <= 0
    return;
end
Ef = ftc(E);
a = abs(Ef);
na = norm(amp);
if na == 0
    return;
end
target = amp(:).' * (norm(a) / na);
ph = complex(ones(size(Ef)));
k = a > 0;
ph(k) = Ef(k) ./ a(k);
E = iftc(((1 - weight) * a + weight * target) .* ph);
end

function res = copra(Tmeas, tau, dt, geom, E0, nIter, Eref, opt, cb)
% Common pulse retrieval algorithm (Geib et al., Optica 6, 495 (2019)).
%   Tmeas : M x N trace on the retrieval grid (negative values allowed)
%   tau   : M delays (fs), need not be equidistant
%   opt   : alpha (step of the global stage), patience (iterations
%           without improvement before the global stage starts), mode
%           ('auto' | 'local' | 'global'), shuffle (random order of the
%           delays in the local stage)
%   cb    : [] or cb(it, G, E, stage) -> true to stop
[M, N] = size(Tmeas);
mdl = modelSetup(N, dt, tau, geom, Eref);
ampMeas = sqrt(max(Tmeas, 0));
E = complex(E0(:).');

[S, B, Sf, T, G, mu, r] = evalField(mdl, E, Tmeas);
% setup: largest gradient norm of the single-delay problems
dS0 = projectMag(Sf, ampMeas / sqrt(max(mu, 1e-300))) - S;
gmax = 0;
for m = 1:M
    g = gradZ(mdl, E, B(m, :), dS0(m, :), m);
    gmax = max(gmax, sum(abs(g).^2));
end

if strcmp(opt.mode, 'global')
    stage = 'global';
else
    stage = 'local';
end
best = struct('E', E, 'G', G, 'mu', mu, 'T', T);
hist = zeros(1, nIter + 1);
hist(1) = G;
nh = 1;
since = 0;
for it = 1:nIter
    if strcmp(stage, 'local')
        gprev = gmax;
        gcur = 0;
        smu = sqrt(max(mu, 1e-300));
        if opt.shuffle
            order = randperm(M);
        else
            order = 1:M;
        end
        for m = order
            [Sm, Bm] = signalField(mdl, E, m);
            dS = projectMag(ftc(Sm), ampMeas(m, :) / smu) - Sm;
            Zm = sum(abs(dS).^2);
            g = gradZ(mdl, E, Bm, dS, m);
            gcur = max(gcur, sum(abs(g).^2));
            den = max(gcur, gprev);
            if den > 0
                E = E - (Zm / den) * g;
            end
        end
        gmax = gcur;
    else
        gr = -4 * mu * N * iftc((Tmeas - mu * T) .* Sf);
        den = sum(abs(gr(:)).^2);
        if den > 0
            dS = -(opt.alpha * r / den) * gr;
            Z = sum(abs(dS(:)).^2);
            g = gradZ(mdl, E, B, dS, ':');
            gn = sum(abs(g).^2);
            if gn > 0
                E = E - (opt.alpha * Z / gn) * g;
            end
        end
    end
    E = fixAlias(E, mdl.base);
    E = applySpectrum(E, opt.specAmp, opt.specWeight);
    [S, B, Sf, T, G, mu, r] = evalField(mdl, E, Tmeas); %#ok<ASGLU>
    nh = nh + 1;
    hist(nh) = G;
    if G < best.G
        best = struct('E', E, 'G', G, 'mu', mu, 'T', T);
        since = 0;
    else
        since = since + 1;
    end
    if strcmp(stage, 'local') && strcmp(opt.mode, 'auto') ...
            && since >= opt.patience
        stage = 'global';
        E = best.E;
        [S, B, Sf, T, G, mu, r] = evalField(mdl, E, Tmeas); %#ok<ASGLU>
        since = 0;
    end
    if ~isempty(cb) && cb(it, best.G, best.E, stage)
        break;
    end
end
res = best;
res.history = hist(1:nh);
res.stage = stage;
end

function res = pcgpa(Tmeas, dt, geom, E0, nIter, Eref, opt, cb)
% Principal components generalized projections (Kane, IEEE J. Quantum
% Electron. 35, 421 (1999)) on the N x N Fourier grid: the trace must be
% N x N with the delays (j - N/2) dt. opt: only the spectral constraint
% (specAmp, specWeight) is used.
N = size(Tmeas, 2);
if size(Tmeas, 1) ~= N
    error('FROGAnalyzer:pcgpa', ...
        'PCGPA needs an N x N trace with the delay step dt.');
end
[base, sgn] = geomInfo(geom);
if any(strcmp(base, {'sd', 'thg'}))
    error('FROGAnalyzer:pcgpa', ...
        ['PCGPA is offered for SHG, PG, TG (E1 or E3 delayed) and ' ...
         'XFROG. Use COPRA for this geometry.']);
end
flipIdx = mod(-(0:N-1), N) + 1;
if sgn < 0
    Tm = Tmeas(flipIdx, :);       % tau -> -tau
else
    Tm = Tmeas;
end
amp = sqrt(max(Tm, 0));
if strcmp(base, 'x')
    g2 = geom;
else
    g2 = base;
end
mdl = modelSetup(N, dt, timeAxis(N, dt), g2, Eref);
[ii, kk] = ndgrid(0:N-1, 0:N-1);
% O(i, k) = S'(j, i) with j the delay that puts gate sample k at time i
lin = mod(ii - kk + floor(N / 2), N) + 1 + ii * N;
E = complex(E0(:).');
gateFixed = [];
if strcmp(base, 'x')
    gateFixed = gateFromReference(Eref(:).', geom);
end

best = [];
hist = zeros(1, nIter + 1);
nh = 0;
for it = 0:nIter
    S = signalField(mdl, E, ':');
    Sf = ftc(S);
    T = abs(Sf).^2;
    [G, mu] = frogError(Tm, T);
    nh = nh + 1;
    hist(nh) = G;
    if isempty(best) || G < best.G
        best = struct('E', E, 'G', G, 'mu', mu, 'T', T);
    end
    if it == nIter
        break;
    end
    if ~isempty(cb) && it > 0 && cb(it, best.G, best.E, 'pcgpa')
        break;
    end
    Sp = projectMag(Sf, amp);
    O = Sp(lin);                              % outer-product form
    % probe = principal left vector of O: one step of the power method on
    % O O^H (for XFROG the gate is known: least-squares probe)
    if strcmp(base, 'x')
        En = O * conj(gateFixed(:)) / sum(abs(gateFixed).^2);
    else
        En = O * (O' * E(:));
    end
    E = En(:).';
    nrm = max(abs(E));
    if nrm > 0
        E = E / nrm;
    end
    E = fixAlias(E, base);
    E = applySpectrum(E, opt.specAmp, opt.specWeight);
end
if sgn < 0
    best.T = best.T(flipIdx, :);
end
res = best;
res.history = hist(1:nh);
res.stage = 'pcgpa';
end

function E0 = initialGuess(Tmeas, tau, dt, kind, specAmp)
% Initial field with a Gaussian envelope whose width follows from the
% delay marginal of the trace.  [initial_guess]
%   'gauss'        : flat phase
%   'gauss-smooth' : smooth random phase (low-pass filtered noise, +-pi)
%   'gauss-random' : independent random phase at every sample
%   'noise'        : complex Gaussian noise under the envelope
%   'spectrum'     : transform-limited pulse of the spectral amplitude
%                    specAmp (flat spectral phase)
N = size(Tmeas, 2);
if strcmp(kind, 'spectrum') && ~isempty(specAmp)
    E0 = iftc(complex(specAmp(:).'));
    E0 = E0 / max(abs(E0));
    return;
end
t = timeAxis(N, dt);
marg = max(sum(Tmeas, 2), 0).';
tau = tau(:).';
if sum(marg) > 0
    c = sum(tau .* marg) / sum(marg);
    sig = sqrt(sum((tau - c).^2 .* marg) / sum(marg));
else
    sig = N * dt / 8;
end
sig = min(max(sig / sqrt(2), 2 * dt), N * dt / 6);
env = exp(-t.^2 / (4 * sig^2));
switch kind
    case 'gauss'
        E0 = complex(env);
    case 'noise'
        E0 = env .* (randn(1, N) + 1i * randn(1, N));
    case 'gauss-smooth'
        k = [0:ceil(N / 2) - 1, -floor(N / 2):-1];
        ph = real(ifft(fft(randn(1, N)) .* exp(-(k / 4).^2)));
        ph = pi * ph / max(abs(ph));
        E0 = env .* exp(1i * ph);
    otherwise
        E0 = env .* exp(2i * pi * rand(1, N));
end
end

function kinds = startKinds(nStarts, withSpectrum)
% Kinds of the initial guesses of a multi-start run: flat phase first
% (the transform-limited pulse of the measured spectrum, if there is
% one), then smooth and fully random phases in turn.  [start_kinds]
if withSpectrum
    kinds = {'spectrum'};
else
    kinds = {'gauss'};
end
for k = 1:max(1, nStarts) - 1
    if mod(k, 2) == 1
        kinds{end+1} = 'gauss-smooth'; %#ok<AGROW>
    else
        kinds{end+1} = 'gauss-random'; %#ok<AGROW>
    end
end
end

function res = runAlgo(Tmeas, tau, dt, geom, algo, E0, n, Eref, opt, cb, trial)
if strcmp(algo, 'pcgpa')
    res = pcgpa(Tmeas, dt, geom, E0, n, Eref, opt, cb);
else
    if trial
        opt.mode = 'local';
    end
    res = copra(Tmeas, tau, dt, geom, E0, n, Eref, opt, cb);
end
end

function res = retrieveField(Tmeas, tau, dt, geom, algo, nIter, nStarts, nTrial, E0, Eref, opt, twinCheck)
% Retrieval with multi-start and, for PG, TG, SD and THG, a second run
% from the time-reversed result (twinCheck).  [retrieve]
if isempty(E0)
    kinds = startKinds(nStarts, ~isempty(opt.specAmp));
    if numel(kinds) == 1
        E0 = initialGuess(Tmeas, tau, dt, kinds{1}, opt.specAmp);
    else
        bestG = Inf;
        for k = 1:numel(kinds)
            rk = runAlgo(Tmeas, tau, dt, geom, algo, ...
                initialGuess(Tmeas, tau, dt, kinds{k}, opt.specAmp), nTrial, Eref, ...
                opt, [], true);
            if rk.G < bestG
                bestG = rk.G;
                E0 = rk.E;
            end
        end
    end
end
res = runAlgo(Tmeas, tau, dt, geom, algo, E0, nIter, Eref, opt, [], false);
if twinCheck && nIter > 0 && any(strcmp(geomInfo(geom), {'pg', 'sd', 'thg'}))
    res2 = runAlgo(Tmeas, tau, dt, geom, algo, timeReverse(res.E), nIter, ...
        Eref, opt, [], false);
    if res2.G < res.G
        res = res2;
    end
end
end

% ---- pulse parameters --------------------------------------------------
function w = fwhmOf(x, y)
% Full width at half maximum from the outermost half-maximum crossings
% (linear interpolation); NaN if the curve does not fall below half of
% its maximum on both sides.  [fwhm]
w = NaN;
if numel(y) < 3 || any(~isfinite(y))
    return;
end
h = 0.5 * max(y);
if h <= 0
    return;
end
idx = find(y >= h);
i1 = idx(1);
i2 = idx(end);
if i1 == 1 || i2 == numel(y)
    return;
end
xl = x(i1 - 1) + (h - y(i1 - 1)) * (x(i1) - x(i1 - 1)) / (y(i1) - y(i1 - 1));
xr = x(i2) + (h - y(i2)) * (x(i2 + 1) - x(i2)) / (y(i2 + 1) - y(i2));
w = abs(xr - xl);
end

function Es = shiftField(E, dt, t0)
% E(t - t0) by the Fourier shift theorem (circular).  [shift_field]
f = freqAxis(numel(E), dt);
Es = iftc(ftc(E) .* exp(-2i * pi * f * t0));
end

function Er = timeReverse(E)
% The SHG-FROG twin E*(-t) on the centered grid.  [time_reverse]
N = numel(E);
if mod(N, 2) == 0
    idx = mod(N - (0:N-1), N) + 1;
else
    idx = N:-1:1;
end
Er = conj(E(idx));
end

function E = normalizeField(E, dt, center)
% Remove the trivial ambiguities for display: intensity centroid at
% t = 0 (if center), zero phase at the intensity peak, peak |E| = 1.
E = complex(E(:).');
I = abs(E).^2;
N = numel(E);
t = timeAxis(N, dt);
if center && sum(I) > 0
    % circular centroid, robust against wrap-around
    z = sum(I .* exp(1i * 2 * pi * t / (N * dt)));
    t0 = angle(z) * N * dt / (2 * pi);
    E = shiftField(E, dt, -t0);
    I = abs(E).^2;
end
[pk, k] = max(I);
if pk > 0
    E = E * exp(-1i * angle(E(k))) / sqrt(pk);
end
end

function out = unwrapFromPeak(p, w)
% Unwrap the phase p outward from the maximum of w; zero at the maximum.
[~, k] = max(w);
out = zeros(size(p));
out(k:end) = unwrap(p(k:end));
left = unwrap(p(k:-1:1));
out(1:k) = left(end:-1:1);
out = out - out(k);
end

function out = pulseParams(E, dt, f0, thr, order)
% Characteristic numbers of the pulse E(t), envelope on the carrier f0
% (1/fs): durations, spectral widths, time-bandwidth product, center
% wavelength and the derivatives of the spectral phase at the center of
% the spectrum (GDD fs^2, TOD fs^3, FOD fs^4; polynomial fit of the given
% order, weighted with the spectral amplitude, where the spectrum is
% above thr * max).  [pulse_parameters]
E = E(:).';
N = numel(E);
t = timeAxis(N, dt);
f = freqAxis(N, dt);
It = abs(E).^2;
Ef = ftc(E);
Sf = abs(Ef).^2;
out.fwhm_t  = fwhmOf(t, It);
out.fwhm_f  = fwhmOf(f, Sf);
out.tbp     = out.fwhm_t * out.fwhm_f;
out.fwhm_tl = fwhmOf(t, abs(iftc(abs(Ef))).^2);
fc = sum(f .* Sf) / sum(Sf);
out.f_center = f0 + fc;
out.wl_center = NaN;
if f0 + fc > 0
    out.wl_center = cLight() / (f0 + fc);
end
[~, kpk] = max(Sf);
out.wl_peak = NaN;
if f0 + f(kpk) > 0
    out.wl_peak = cLight() / (f0 + f(kpk));
end
out.fwhm_wl = NaN;
h = 0.5 * max(Sf);
idx = find(Sf >= h);
if idx(1) > 1 && idx(end) < N
    i1 = idx(1);
    i2 = idx(end);
    fl = f(i1 - 1) + (h - Sf(i1 - 1)) * (f(i1) - f(i1 - 1)) / (Sf(i1) - Sf(i1 - 1));
    fr = f(i2) + (h - Sf(i2)) * (f(i2 + 1) - f(i2)) / (Sf(i2 + 1) - Sf(i2));
    if f0 + fl > 0
        out.fwhm_wl = cLight() / (f0 + fl) - cLight() / (f0 + fr);
    end
end
phi = unwrapFromPeak(-angle(Ef), Sf);
w = 2 * pi * (f - fc);
m = Sf >= thr * max(Sf);
coef = NaN(1, order + 1);
if nnz(m) > order + 1
    wt = sqrt(Sf(m)).';
    wmax = max(abs(w(m)));
    wn = (w(m) / wmax).';
    V = zeros(numel(wn), order + 1);
    for p = 0:order
        V(:, p + 1) = wn.^p;
    end
    c = (V .* wt) \ (phi(m).' .* wt);
    coef = c.' ./ wmax.^(0:order);
end
fact = [1 1 2 6 24 120 720];
d = coef .* fact(1:order + 1);
d(end + 1:5) = NaN;
out.gd  = d(2);
out.gdd = d(3);
out.tod = d(4);
out.fod = d(5);
out.phase_coef = coef;
end

function [err, Ea] = fieldError(E, Etrue, dt, allowReversal)
% Smallest relative rms difference between E and Etrue over the trivial
% ambiguities (complex factor, time shift and, if allowed, time
% reversal); Ea is E brought onto Etrue.  [field_error]
E = E(:).';
Etrue = Etrue(:).';
cands = {E};
if allowReversal
    cands{2} = timeReverse(E);
end
N = numel(Etrue);
f = freqAxis(N, dt);
Ft = ftc(Etrue);
err = Inf;
Ea = E;
gr = (sqrt(5) - 1) / 2;
for q = 1:numel(cands)
    Fc = ftc(cands{q});
    cc = ifft(ifftshift(Ft .* conj(Fc)));
    [~, k0] = max(abs(cc));
    k0 = k0 - 1;
    if k0 < floor(N / 2)
        t0 = k0 * dt;
    else
        t0 = (k0 - N) * dt;
    end
    ov = @(tt) -abs(sum(Ft .* conj(Fc .* exp(-2i * pi * f * tt))));
    % golden-section refinement of the shift within one sample
    a = t0 - dt;
    b = t0 + dt;
    c = b - gr * (b - a);
    d = a + gr * (b - a);
    for it = 1:60
        if ov(c) < ov(d)
            b = d;
        else
            a = c;
        end
        c = b - gr * (b - a);
        d = a + gr * (b - a);
    end
    ts = 0.5 * (a + b);
    Es = iftc(Fc .* exp(-2i * pi * f * ts));
    s = sum(conj(Es) .* Etrue) / sum(conj(Es) .* Es);
    Ec = s * Es;
    e = norm(Ec - Etrue) / norm(Etrue);
    if e < err
        err = e;
        Ea = Ec;
    end
end
end

% ---- from the measured trace to the grid ------------------------------
function I = subtractBackground(I, mode, nEdge, value)
% Background subtraction on a raw trace I (delay x wavelength).
%   'none' | 'constant' (value) | 'edge' (for each wavelength the mean of
%   the first and last nEdge delays) | 'corner' (one number: mean of the
%   four corners, nEdge delays x 5 % of the wavelengths)
switch mode
    case 'none'
    case 'constant'
        I = I - value;
    case 'edge'
        n = max(1, min(floor(nEdge), floor(size(I, 1) / 2)));
        bg = 0.5 * (mean(I(1:n, :), 1) + mean(I(end - n + 1:end, :), 1));
        I = I - bg;
    case 'corner'
        n = max(1, min(floor(nEdge), floor(size(I, 1) / 2)));
        k = max(1, round(0.05 * size(I, 2)));
        c = [mean(mean(I(1:n, 1:k))), mean(mean(I(1:n, end - k + 1:end))), ...
             mean(mean(I(end - n + 1:end, 1:k))), ...
             mean(mean(I(end - n + 1:end, end - k + 1:end)))];
        I = I - mean(c);
    otherwise
        error('FROGAnalyzer:background', 'Unknown background mode: %s', mode);
end
end

function [x, Tx, note] = traceForExport(fG, T, useWl)
% Trace on the retrieval grid for "Export results" (T: delays x
% frequencies, fG ascending in 1/fs). Frequency: x = signal frequency
% (THz), intensity per unit frequency as on the grid. Wavelength: x =
% signal wavelength (nm), ascending, and the intensity per unit
% wavelength I_lambda = I_f c / lambda^2, the inverse of the Jacobian
% applied when a trace is loaded (toFrequency); the wavelength steps
% are then unequal.
fG = fG(:).';
if useWl && all(fG > 0)
    wl = cLight() ./ fG;
    Tx = T .* (cLight() ./ wl.^2);
    x = fliplr(wl);
    Tx = fliplr(Tx);
    note = ['first row: delay (fs); first column: signal wavelength ' ...
        '(nm, unequal steps); intensity per unit wavelength on the ' ...
        'retrieval grid'];
else
    x = 1e3 * fG;
    Tx = T;
    note = ['first row: delay (fs); first column: signal frequency ' ...
        '(THz); intensity per unit frequency on the retrieval grid'];
end
end

function [f, If] = toFrequency(wl, I, jacobian)
% Wavelength axis (nm) -> frequency axis (1/fs), ascending. With
% jacobian the intensity per unit wavelength becomes intensity per unit
% frequency (I_f = I_lambda lambda^2 / c).
wl = wl(:).';
f = cLight() ./ wl;
if jacobian
    I = I .* (wl.^2 / cLight());
end
[f, order] = sort(f);
If = I(:, order);
end

function [x1, x2] = extentOf(x, m, level)
% Range of x where the marginal m exceeds level * max.
m = max(m, 0);
idx = find(m >= level * max(m));
x1 = x(idx(1));
x2 = x(idx(end));
end

function c = delayCenter(delay, I)
% Intensity-weighted mean delay (zero delay of an SHG trace).
m = max(sum(I, 2), 0).';
m(m < 0.05 * max(m)) = 0;
c = sum(delay(:).' .* m) / sum(m);
end

function c = freqCenter(f, I)
m = max(sum(I, 1), 0);
m(m < 0.05 * max(m)) = 0;
c = sum(f(:).' .* m) / sum(m);
end

function [N, dt, fill] = autoGrid(delay, f, I, N, fillMax, level)
% Time step dt (fs) that fills the delay and the frequency axis of an
% N x N Fourier grid equally. With N = [] the smallest power of two is
% chosen for which the trace (above level * max of its marginals) covers
% at most the fraction fillMax of both axes.
[t1, t2] = extentOf(delay(:).', sum(I, 2).', level);
[f1, f2] = extentOf(f(:).', sum(I, 1), level);
dtau = max(t2 - t1, 1e-12);
dfr = max(f2 - f1, 1e-12);
if isempty(N)
    N = 64;
    while sqrt(dtau * dfr / N) > fillMax && N < 4096
        N = N * 2;
    end
end
dt = sqrt(dtau / (N * dfr));
fill = sqrt(dtau * dfr / N);
end

function out = resampleAxis(x, Y, xq)
% Resample the rows of Y(x) at the equidistant points xq, averaging over
% one cell of xq (area preserving); zero outside the range of x.
x = x(:);
xq = xq(:);
d = xq(2) - xq(1);
C = zeros(size(Y));
C(:, 2:end) = cumsum(0.5 * (Y(:, 2:end) + Y(:, 1:end - 1)) .* diff(x).', 2);
lo = min(max(xq - 0.5 * d, x(1)), x(end));
hi = min(max(xq + 0.5 * d, x(1)), x(end));
Ct = C.';                                  % numel(x) x rows
out = (interp1(x, Ct, hi) - interp1(x, Ct, lo)).' / d;
end

function [T, tg, fg] = resampleToGrid(delay, f, I, N, dt, f0, tau0)
% Trace on the N x N Fourier grid: frequencies f0 + (n - N/2) / (N dt),
% delays (m - N/2) dt after moving tau0 to zero; zero outside the data.
[delay, order] = sort(delay(:).');
delay = delay - tau0;
I = I(order, :);
fg = f0 + freqAxis(N, dt);
tg = timeAxis(N, dt);
A = resampleAxis(f, I, fg);               % M0 x N
T = resampleAxis(delay, A.', tg).';       % N x N
end

function T = medianLow(T, level)
% Values below level (fraction of the peak) replaced by the median of
% their 3 x 3 neighborhood (edges repeated): removes isolated noise
% spikes in the wings and leaves the trace itself unchanged.  [median_low]
pk = max(T(:));
if ~(pk > 0) || level <= 0, return; end
[M, N] = size(T);
P = T([1, 1:M, M], [1, 1:N, N]);
S = zeros(M, N, 9);
k = 0;
for a = 0:2
    for b = 0:2
        k = k + 1;
        S(:, :, k) = P(1 + a:M + a, 1 + b:N + b);
    end
end
Md = median(S, 3);
low = T < level * pk;
T(low) = Md(low);
end

function T = lowpassTrace(T, r)
% Fourier low-pass filter of a grid trace (Fittinghoff et al., JOSA B 12,
% 1955 (1995)): only the spatial frequencies within r times the Nyquist
% frequency (elliptical region, both axes) are kept.  [lowpass_trace]
[M, N] = size(T);
km = mod((0:M-1).' + floor(M / 2), M) - floor(M / 2);
kn = mod((0:N-1) + floor(N / 2), N) - floor(N / 2);
keep = (km / (M / 2)).^2 + (kn / (N / 2)).^2 <= r^2;
T = real(ifft2(fft2(T) .* keep));
end

function T = cornerSuppress(T, D)
% Corner suppression (Fittinghoff et al. 1995): the trace times a round
% super-Gaussian window centered on the grid, half height at the
% diameter D (fraction of the grid; 1 = the edges).  [corner_suppress]
[M, N] = size(T);
y = ((0:M-1).' - floor(M / 2)) / (M / 2);
x = ((0:N-1) - floor(N / 2)) / (N / 2);
rho2 = y.^2 + x.^2;
T = T .* exp(-log(2) * (rho2 / D^2).^6);
end

function T = cleanTrace(T, clipNegative, threshold)
% Peak 1; optionally negative values and values below threshold
% (fraction of the peak) set to zero.
pk = max(T(:));
if pk > 0
    T = T / pk;
end
if clipNegative
    T = max(T, 0);
end
if threshold > 0
    T(T < threshold) = 0;
end
end

function s = noiseRms(X)
% Rms noise of background-subtracted data, estimated from its negative
% values: where there is no signal the values scatter around zero, and
% signal hardly ever turns a value negative. Zero if there are fewer than
% 10 negative values.  [noise_rms]
v = X(X < 0);
if numel(v) < 10
    s = 0;
else
    s = sqrt(mean(v(:).^2));
end
end

function [out, base] = cleanSpectrum(S, level, margin)
% Measured spectrum of the pulse (values on an ascending axis) ->
% spectrum for the marginal correction and the spectral constraint.
% The signal is where the spectrum smoothed over 5 pixels exceeds its
% median by level times its noise (noise from neighboring differences).
% This region is widened by margin x its extent (at least 10 pixels) on
% each side; the median of the rest is the baseline (dark level), taken
% as 0 if fewer than 10 % of the pixels are left. Outside the widened
% region the spectrum is set to 0, inside negative values are set to 0,
% and the peak is 1.  [clean_spectrum]
S = S(:).';
n = numel(S);
d = diff(S);
sig = 1.4826 * median(abs(d - median(d))) / sqrt(2);
if n >= 5
    k = 5;
elseif n >= 3
    k = 3;
else
    k = 1;
end
Ss = smoothBox(S, 1, k);
b0 = median(S);
pk = max(Ss) - b0;
thr = max(level * sig / sqrt(k), 0.02 * pk);
idx = find(Ss - b0 > thr);
if isempty(idx)
    [~, idx] = max(Ss);
end
m = max(10, round(margin * (idx(end) - idx(1))));
keep = false(1, n);
for i = idx
    keep(max(1, i - m):min(n, i + m)) = true;
end
off = ~keep;
if nnz(off) >= max(10, 0.1 * n)
    base = median(S(off));
else
    base = 0;
end
out = zeros(1, n);
out(keep) = max(S(keep) - base, 0);
if max(out) > 0
    out = out / max(out);
end
end

function S = smoothBox(X, nd, nw)
% Moving average over nd delays x nw wavelengths (odd numbers), with zero
% padding and division by the number of points inside the data.
% [smooth_box]
K = ones(nd, nw);
S = conv2(X, K, 'same') ./ conv2(ones(size(X)), K, 'same');
end

function s = columnNoise(X)
% Rms noise of every column (wavelength) of X (delay x wavelength), from
% the differences between neighboring delays: 1.4826 x median absolute
% deviation / sqrt(2). A signal that changes smoothly with delay hardly
% changes it; a delay-independent background does not enter. Columns
% without any scatter get 10 % of the median noise.  [column_noise]
d = diff(X, 1, 1);
s = 1.4826 * median(abs(d - median(d, 1)), 1) / sqrt(2);
pos = s(s > 0);
if isempty(pos)
    fl = 1;
else
    fl = 0.1 * median(pos);
end
s = max(s, fl);
end

function [nd, nw] = smoothSizes(M, K)
% Size of the smoothing box for an M x K data matrix.
nd = 1;
if M >= 3, nd = 3; end
nw = 1;
if K >= 5
    nw = 5;
elseif K >= 3
    nw = 3;
end
end

function r = findTrace(wl, I, level, margin)
% Wavelength range of the FROG trace in raw data that cover a much wider
% range (e.g. 170-900 nm with scatter of the fundamental). The trace is
% the signal that changes with delay: the median over the delays
% (delay-independent background, scattered light, dark level) is
% subtracted, the data are smoothed over 3 delays x 5 pixels, and a
% pixel column belongs to a signal band where its maximum over the
% delays exceeds level times its noise. Bands closer than 1 % of the
% pixels are joined; the band with the largest signal is the trace.
%   wl : wavelengths (ascending), I : raw data (delay x wavelength)
%   r.found  : false if no band was found
%   r.range  : suggested crop = band +- margin x band width (at least
%              10 pixels), within the data
%   r.band   : [lo hi] of the trace
%   r.others : other bands with at least 5 % of its signal, one per row
%   [find_trace]
wl = wl(:).';
r = struct('found', false, 'range', [NaN NaN], 'band', [NaN NaN], ...
    'others', zeros(0, 2));
[M, K] = size(I);
D = I - median(I, 1);
[nd, nw] = smoothSizes(M, K);
Ds = smoothBox(D, nd, nw);
Z = Ds ./ (columnNoise(D) / sqrt(nd * nw));
score = max(Z, [], 1);
idx = find(score > level);
if isempty(idx)
    return;
end
gap = max(3, round(0.01 * K));
bands = zeros(0, 2);
a = idx(1);
p = idx(1);
for k = idx(2:end)
    if k - p > gap
        bands(end+1, :) = [a, p]; %#ok<AGROW>
        a = k;
    end
    p = k;
end
bands(end+1, :) = [a, p];
nb = size(bands, 1);
strength = zeros(1, nb);
for q = 1:nb
    cols = bands(q, 1):bands(q, 2);
    Zq = Z(:, cols);
    Dq = Ds(:, cols);
    strength(q) = sum(Dq(Zq > 3));
end
[~, order] = sort(-strength);
best = bands(order(1), :);
step = median(diff(wl));
pad = max(margin * (wl(best(2)) - wl(best(1))), 10 * step);
r.found = true;
r.band = [wl(best(1)), wl(best(2))];
r.range = [max(wl(1), wl(best(1)) - pad), min(wl(end), wl(best(2)) + pad)];
for q = order(2:end)
    if strength(q) >= 0.05 * strength(order(1))
        r.others(end+1, :) = [wl(bands(q, 1)), wl(bands(q, 2))];
    end
end
end

function [D, crange] = rawDisplay(I, mode)
% Image of the raw data for the chosen color scale: 'lin' (as loaded,
% automatic color range), 'sqrt' or 'log' (3 decades) of the data above
% their 5 % quantile, normalized to the peak.
crange = [];
if strcmp(mode, 'lin')
    D = I;
    return;
end
v = sort(I(:));
base = v(max(1, round(0.05 * numel(v))));
D = max(I - base, 0);
pk = max(D(:));
if pk > 0
    D = D / pk;
end
if strcmp(mode, 'sqrt')
    D = sqrt(D);
    crange = [0, 1];
else
    D = log10(max(D, 1e-3));
    crange = [-3, 0];
end
end

function [N, dt, f0, tau0] = autoSetup(delay, f, I, N, fillMax, level)
% Grid size, time step, trace center (1/fs) and zero delay from the data
% (delay x frequency, background subtracted). Only points where the data
% smoothed over 3 delays x 5 pixels exceed four times their noise are
% used, so that noise does not widen the grid or pull the centers. The
% noise is estimated for every column, because it changes along the
% spectrum (Jacobian, shot noise of scattered light). If the data cover
% more than the trace, only the band that findTrace finds is used.
% [auto_setup]
f = f(:).';
[M, K] = size(I);
[nd, nw] = smoothSizes(M, K);
sig = columnNoise(I) / sqrt(nd * nw);
Ic = max(I, 0);
Ic(smoothBox(I, nd, nw) <= 4 * sig) = 0;
band = findTrace(f, I, 6, 0.5);
if band.found
    Ic(:, f < band.range(1) | f > band.range(2)) = 0;
end
if max(Ic(:)) <= 0
    Ic = max(I, 0);
end
tau0 = delayCenter(delay, Ic);
f0 = freqCenter(f, Ic);
[N, dt] = autoGrid(delay, f, Ic, N, fillMax, level);
end

function thr = autoThreshold(T)
% Threshold (fraction of the peak) for a grid trace: three times the
% noise estimated from its negative values.  [auto_threshold]
pk = max(T(:));
if pk <= 0
    thr = 0;
else
    thr = 3 * noiseRms(T) / pk;
end
end

function T = symmetrizeDelay(T)
% Average an N x N trace with its mirror image in delay.
N = size(T, 1);
idx = mod(-(0:N-1), N) + 1;
T = 0.5 * (T + T(idx, :));
end

function e = edgeFraction(T)
% Largest value on the border of the grid relative to the peak.
b = max([max(T(1, :)), max(T(end, :)), max(T(:, 1)), max(T(:, end))]);
e = b / max(T(:));
end

function [marg, acg] = shgMarginal(T, fg, f0sig, fSpec, SSpec)
% Frequency marginal of an SHG trace and the autoconvolution of the
% fundamental spectrum (SSpec per unit frequency at fSpec, 1/fs), both
% on the frequency grid fg of the trace and with unit sum.
N = numel(fg);
df = fg(2) - fg(1);
marg = max(sum(T, 1), 0);
fb = f0sig / 2 + ((0:N-1) - floor(N / 2)) * df;
[fs, order] = sort(fSpec(:).');
Ss = SSpec(:).';
Ss = Ss(order);
S = max(interp1(fs, Ss, fb, 'linear', 0), 0);
ac = conv(S, S);
fac = 2 * fb(1) + (0:numel(ac) - 1) * df;
acg = interp1(fac, ac, fg, 'linear', 0);
if sum(marg) > 0
    marg = marg / sum(marg);
end
if sum(acg) > 0
    acg = acg / sum(acg);
end
end

function [tauBest, Ebest, Gbest] = fitZeroDelay(makeTrace, tau, dt, geom, Estart, tau0, halfRange, nCoarse, nRefine, tol, Eref, opt, cb)
% Zero delay of a trace that is not symmetric in delay (PG, TG, SD, THG).
% For a trial value of the zero delay the field Estart is refined with
% nRefine COPRA iterations of the global stage; the FROG error reached is
% minimized over the zero delay: nCoarse equidistant values in
% tau0 +- halfRange first, then a golden-section search around the best
% of them.  [fit_zero_delay]
%   makeTrace(tau0) -> trace on the retrieval grid for this zero delay
%   opt : options of COPRA (spectral constraint); the global stage is used
%   cb : [] or cb(k, tauBest, Gbest) -> true to stop
st.Estart = complex(Estart(:).');
st.E = st.Estart;
st.G = Inf;
st.tau0 = tau0;
st.n = 0;
xs = tau0 + halfRange * (2 * (0:nCoarse - 1) / (nCoarse - 1) - 1);
cs = zeros(1, nCoarse);
for k = 1:nCoarse
    [cs(k), st] = zeroDelayCost(xs(k), st, makeTrace, tau, dt, geom, nRefine, Eref, opt);
    if ~isempty(cb) && cb(st.n, st.tau0, st.G)
        tauBest = st.tau0;
        Ebest = st.E;
        Gbest = st.G;
        return;
    end
end
[~, k] = min(cs);
step = xs(2) - xs(1);
a = xs(k) - step;
b = xs(k) + step;
gr = (sqrt(5) - 1) / 2;
c = b - gr * (b - a);
d = a + gr * (b - a);
[fc, st] = zeroDelayCost(c, st, makeTrace, tau, dt, geom, nRefine, Eref, opt);
[fd, st] = zeroDelayCost(d, st, makeTrace, tau, dt, geom, nRefine, Eref, opt);
while b - a > tol
    if fc < fd
        b = d;
        d = c;
        fd = fc;
        c = b - gr * (b - a);
        [fc, st] = zeroDelayCost(c, st, makeTrace, tau, dt, geom, nRefine, Eref, opt);
    else
        a = c;
        c = d;
        fc = fd;
        d = a + gr * (b - a);
        [fd, st] = zeroDelayCost(d, st, makeTrace, tau, dt, geom, nRefine, Eref, opt);
    end
    if ~isempty(cb) && cb(st.n, st.tau0, st.G)
        break;
    end
end
tauBest = st.tau0;
Ebest = st.E;
Gbest = st.G;
end

function [G, st] = zeroDelayCost(x, st, makeTrace, tau, dt, geom, nRefine, Eref, opt)
% FROG error for the zero delay x after refining the starting field;
% st keeps the best value found.
opt.mode = 'global';
r = copra(makeTrace(x), tau, dt, geom, st.Estart, nRefine, Eref, opt, []);
st.n = st.n + 1;
G = r.G;
if r.G < st.G
    st.E = r.E;
    st.G = r.G;
    st.tau0 = x;
end
end

% ---- simulation -------------------------------------------------------
function p = defaultPulse()
p = struct('fwhm_tl', 30, 'shape', 'gauss', 'gdd', 0, 'tod', 0, ...
    'fod', 0, 'spm', 0, 'dblAmp', 0, 'dblSep', 0, 'dblPhase', 0);
end

function E = makePulse(N, dt, p)
% Complex envelope E(t) on the centered grid.  [make_pulse]
%   p.fwhm_tl : transform-limited intensity FWHM (fs)
%   p.shape   : 'gauss' or 'sech2'
%   p.gdd, p.tod, p.fod : spectral phase (fs^2, fs^3, fs^4)
%   p.spm     : peak nonlinear phase (rad), applied after the spectral phase
%   p.dblAmp, p.dblSep, p.dblPhase : replica a E(t - sep) exp(i phase)
t = timeAxis(N, dt);
f = freqAxis(N, dt);
if strcmp(p.shape, 'sech2')
    E = complex(1 ./ cosh(t * (2 * acosh(sqrt(2)) / p.fwhm_tl)));
else
    E = complex(exp(-2 * log(2) * (t / p.fwhm_tl).^2));
end
w = 2 * pi * f;
phi = p.gdd / 2 * w.^2 + p.tod / 6 * w.^3 + p.fod / 24 * w.^4;
E = iftc(ftc(E) .* exp(-1i * phi));
if p.spm ~= 0
    I = abs(E).^2;
    E = E .* exp(-1i * p.spm * I / max(I));
end
if p.dblAmp ~= 0
    E = E + p.dblAmp * exp(1i * p.dblPhase) * shiftField(E, dt, p.dblSep);
end
E = E / max(abs(E));
end

function T = simulateTrace(E, dt, geom, tau, Eref, noiseAdd, noiseMult)
% Trace of E (peak 1) with additive Gaussian noise (rms noiseAdd, in
% units of the peak) and signal-dependent noise (rms noiseMult sqrt(T)).
mdl = modelSetup(numel(E), dt, tau, geom, Eref);
S = signalField(mdl, E(:).', ':');
T = abs(ftc(S)).^2;
T = T / max(T(:));
if noiseMult > 0
    T = T + noiseMult * sqrt(max(T, 0)) .* randn(size(T));
end
if noiseAdd > 0
    T = T + noiseAdd * randn(size(T));
end
end

function [wl, out] = traceToWavelength(T, fg, nWl, level)
% Turn a grid trace (per unit frequency) into what a spectrometer
% records: intensity per unit wavelength on an equidistant wavelength
% axis that covers the part of the trace above level; out is M x nWl.
marg = sum(T, 1);
idx = find(marg >= level * max(marg));
fpos = fg(fg > 0);
flo = max(fg(max(idx(1) - 2, 1)), fpos(1));
fhi = fg(min(idx(end) + 2, numel(fg)));
wl = linspace(cLight() / fhi, cLight() / flo, nWl);
fq = min(max(cLight() ./ wl, fg(1)), fg(end));
out = interp1(fg(:), T.', fq(:)).' .* (cLight() ./ wl.^2);
out = out / max(out(:));
end

% ---- self test --------------------------------------------------------
function ok = runSelfTest()
% Deterministic checks against values of the Python implementation.
ref = selfTestReference();
val = selfTestValues();
names = fieldnames(ref);
ok = true;
nBad = 0;
fprintf('FROGAnalyzer v%s self test\n', FROGAnalyzer.Version);
for k = 1:numel(names)
    nm = names{k};
    if ~isfield(val, nm)
        fprintf('  %-28s MISSING\n', nm);
        ok = false;
        nBad = nBad + 1;
        continue;
    end
    a = val.(nm);
    b = ref.(nm);
    dev = abs(a - b) / max(abs(b), 1e-9);
    tol = 1e-6;
    if strncmp(nm, 'fit_', 4)
        tol = 0.02;      % result of a search: steps may differ slightly
    end
    good = dev < tol;
    if good
        word = 'ok';
    else
        word = 'FAILED';
        ok = false;
        nBad = nBad + 1;
    end
    fprintf('  %-28s %-22.14g expected %-22.14g %s\n', nm, a, b, word);
end
if ok
    fprintf('All %d checks passed.\n', numel(names));
else
    fprintf('%d of %d checks FAILED.\n', nBad, numel(names));
end
end

function val = selfTestValues()
% The numbers of the self test (same sequence as tests/selftest_ref.py).
N = 64;
dt = 5;
p = defaultPulse();
p.fwhm_tl = 30;  p.gdd = 300;  p.tod = 5000;  p.spm = 1.0;
p.dblAmp = 0.3;  p.dblSep = 60;  p.dblPhase = 0.7;
E = makePulse(N, dt, p);
pr = defaultPulse();
pr.fwhm_tl = 40;  pr.gdd = 200;
Eref = makePulse(N, dt, pr);
tau = timeAxis(N, dt);
val.pulse_energy = sum(abs(E).^2);
val.pulse_re20 = real(E(20));
val.pulse_im40 = imag(E(40));

geoms = {'shg', 'pg', 'tg1', 'tg2', 'sd', 'thg', 'xsfg', 'xdfg', 'xpg'};
Tall = struct();
for k = 1:numel(geoms)
    g = geoms{k};
    Tg = simulateTrace(E, dt, g, tau, Eref, 0, 0);
    Tall.(g) = Tg;
    val.(['trace_sum_' g]) = sum(Tg(:));
    val.(['trace_pix_' g]) = Tg(25, 30);
end
E0 = initialGuess(Tall.shg, tau, dt, 'gauss', []);
val.guess_energy = sum(abs(E0).^2);
mdl = modelSetup(N, dt, tau, 'shg', []);
S0 = signalField(mdl, E0, ':');
val.guess_G_shg = frogError(Tall.shg, abs(ftc(S0)).^2);

gl = {'shg', 'pg', 'tg1', 'xsfg', 'xpg'};
for k = 1:numel(gl)
    g = gl{k};
    r = pcgpa(Tall.(g), dt, g, initialGuess(Tall.(g), tau, dt, 'gauss', []), ...
        25, Eref, copraOptions(), []);
    val.(['pcgpa_G_' g]) = r.G;
end
opt = copraOptions();
opt.mode = 'global';
gl = {'shg', 'pg', 'tg1', 'sd', 'thg', 'xdfg'};
for k = 1:numel(gl)
    g = gl{k};
    r = copra(Tall.(g), tau, dt, g, initialGuess(Tall.(g), tau, dt, 'gauss', []), ...
        25, Eref, opt, []);
    val.(['copra_global_G_' g]) = r.G;
end
opt.mode = 'local';
opt.shuffle = false;
gl = {'shg', 'pg', 'sd', 'thg', 'xpg'};
for k = 1:numel(gl)
    g = gl{k};
    r = copra(Tall.(g), tau, dt, g, initialGuess(Tall.(g), tau, dt, 'gauss', []), ...
        3, Eref, opt, []);
    val.(['copra_local_G_' g]) = r.G;
end

pp = pulseParams(E, dt, cLight() / 800, 0.01, 4);
val.par_fwhm_t = pp.fwhm_t;
val.par_fwhm_tl = pp.fwhm_tl;
val.par_fwhm_f = pp.fwhm_f;
val.par_wl_center = pp.wl_center;
val.par_fwhm_wl = pp.fwhm_wl;
val.par_gdd = pp.gdd;
val.par_tod = pp.tod;

n = (0:N-1) - floor(N / 2);
Etw = shiftField(timeReverse(E), dt, 7.3) * (0.5 - 0.2i);
val.field_error_twin = 1 + fieldError(Etw, E, dt, true);
val.alias_fix = 1 + norm(fixAlias(E .* (-1).^n, 'shg') - E);
En = normalizeField(shiftField(E, dt, 12.3) * exp(0.4i), dt, true);
val.norm_re30 = real(En(30));
val.norm_im30 = imag(En(30));

f0s = 2 * cLight() / 800;
fg = f0s + freqAxis(N, dt);
[wl, Iw] = traceToWavelength(Tall.shg, fg, 256, 1e-4);
val.wl_first = wl(1);
val.wl_last = wl(end);
val.raw_sum = sum(Iw(:));
Ib = subtractBackground(Iw + 0.01, 'edge', 2, 0);
val.bg_edge_sum = sum(Ib(:));
Ic = subtractBackground(Iw + 0.01, 'corner', 2, 0);
val.bg_corner_sum = sum(Ic(:));
[f, If] = toFrequency(wl, Iw, true);
val.delay_center = 1 + delayCenter(tau, If);
val.freq_center = freqCenter(f, If);
[N2, dt2, fill2] = autoGrid(tau, f, If, [], 1/3, 0.01);
val.auto_N = N2;
val.auto_dt = dt2;
val.auto_fill = fill2;
Tg = resampleToGrid(tau, f, If, N, dt, f0s, 0);
Tg = cleanTrace(Tg, true, 0);
val.regrid_sum = sum(Tg(:));
val.regrid_pix = Tg(25, 30);
val.regrid_dev = 1 + max(abs(Tg(:) - Tall.shg(:)));
Ts = symmetrizeDelay(Tall.pg);
val.sym_pix = Ts(20, 33);
val.edge_fraction = 1 + edgeFraction(Tall.shg);
fS = cLight() / 800 + freqAxis(N, dt);
[mg, ac] = shgMarginal(Tall.shg, fg, f0s, fS, abs(ftc(E)).^2);
val.marginal_overlap = sum(mg .* ac) / sqrt(sum(mg.^2) * sum(ac.^2));

% noise estimate and automatic setup with a deterministic pseudo-noise
[jj, ii] = meshgrid(0:size(Iw, 2) - 1, 0:size(Iw, 1) - 1);
In = Iw + 0.01 * sin(12.9898 * ii + 78.233 * jj);
val.noise_rms = noiseRms(In);
[fn, Ifn] = toFrequency(wl, In, true);
[N3, dt3, f03, tau03] = autoSetup(tau, fn, Ifn, [], 1/3, 0.01);
val.setup_N = N3;
val.setup_dt = dt3;
val.setup_f0 = f03;
val.setup_tau0 = 1 + tau03;
Tn = resampleToGrid(tau, fn, Ifn, N, dt, f0s, 0);
% noise filters
Tf = lowpassTrace(Tn, 0.5);
val.lowpass_pix = Tf(31, 34);
val.lowpass_abs = sum(abs(Tf(:)));
Tc = cornerSuppress(Tn, 0.6);
val.corner_sum = sum(Tc(:));
Tm = medianLow(Tn, 0.05);
val.median_sum = sum(Tm(:));
val.auto_threshold = autoThreshold(Tn);
Tn = cleanTrace(Tn, false, val.auto_threshold);
val.thr_sum = sum(Tn(:));

% find trace in a wide spectral range with delay-independent scatter
wl2 = linspace(250, 900, 700);
Iw2 = zeros(size(Iw, 1), numel(wl2));
for m = 1:size(Iw, 1)
    Iw2(m, :) = interp1(wl, Iw(m, :), wl2, 'linear', 0);
end
scat = 2 * exp(-((wl2 - 800) / 20).^2);
[jj2, ii2] = meshgrid(0:numel(wl2) - 1, 0:size(Iw2, 1) - 1);
Iw2 = Iw2 + scat + 0.01 * (1 + 3 * scat) .* sin(12.9898 * ii2 + 78.233 * jj2);
ftr = findTrace(wl2, Iw2, 6, 0.5);
val.find_found = 1 + double(ftr.found);
val.find_lo = ftr.band(1);
val.find_hi = ftr.band(2);
val.find_w1 = ftr.range(1);
val.find_w2 = ftr.range(2);
val.find_others = 1 + size(ftr.others, 1);
[f2, If2] = toFrequency(wl2, subtractBackground(Iw2, 'edge', 2, 0), true);
[N4, dt4, f04, tau04] = autoSetup(tau, f2, If2, [], 1/3, 0.01);
val.wide_N = N4;
val.wide_dt = dt4;
val.wide_f0 = f04;
val.wide_tau0 = 1 + tau04;

% zero-delay fit on a PG trace whose delay axis is off by 2 fs
f0p = cLight() / 800;
[wlp, Ip] = traceToWavelength(Tall.pg, f0p + freqAxis(N, dt), 256, 1e-4);
[fp, Ifp] = toFrequency(wlp, Ip, true);
makeTrace = @(x) cleanTrace(resampleToGrid(tau + 2.0, fp, Ifp, N, dt, f0p, x), ...
    true, 0);
[tb, ~, Gb] = fitZeroDelay(makeTrace, tau, dt, 'pg', E, 3.1, 2 * dt, 7, ...
    10, 0.02 * dt, [], copraOptions(), []);
val.fit_tau0 = 10 + tb;
val.fit_G = 1 + Gb;

% measured spectrum: baseline, noise, spectral constraint
wlsT = linspace(300, 1000, 900);
Sraw = exp(-((wlsT - 800) / 20).^2) + 0.05 + 0.01 * sin(12.9898 * (0:899));
[Sc, bS] = cleanSpectrum(Sraw, 5, 0.25);
nzS = find(Sc > 0);
val.clean_base = bS;
val.clean_sum = sum(Sc);
val.clean_lo = wlsT(nzS(1));
val.clean_hi = wlsT(nzS(end));
amp = abs(ftc(E));
Ea = applySpectrum(initialGuess(Tall.pg, tau, dt, 'gauss', []), amp, 0.5);
val.applyspec_re = real(Ea(30));
val.applyspec_im = imag(Ea(30));
E0s = initialGuess(Tall.pg, tau, dt, 'spectrum', amp);
val.guess_spec_re = real(E0s(33));
opt = copraOptions();
opt.mode = 'global';
opt.specAmp = amp;
r = copra(Tall.pg, tau, dt, 'pg', E0s, 25, Eref, opt, []);
val.copra_spec_G_pg = r.G;
r = pcgpa(Tall.shg, dt, 'shg', E0s, 25, Eref, opt, []);
val.pcgpa_spec_G_shg = r.G;
end

function ref = selfTestReference()
% Reference values written by tests/selftest_ref.py.
ref = struct();
%#SELFTEST-BEGIN
ref.pulse_energy = 9.2492699809723558e+00;
ref.pulse_re20 = 5.6797559969974751e-04;
ref.pulse_im40 = 1.8353507064571239e-01;
ref.trace_sum_shg = 1.4887568501334749e+02;
ref.trace_pix_shg = 1.9288458496150351e-01;
ref.trace_sum_pg = 8.9912292990393098e+01;
ref.trace_pix_pg = 2.3291396709936441e-01;
ref.trace_sum_tg1 = 8.9912292990393127e+01;
ref.trace_pix_tg1 = 6.3672659246376440e-02;
ref.trace_sum_tg2 = 9.1883744378936910e+01;
ref.trace_pix_tg2 = 1.2131746538666924e-01;
ref.trace_sum_sd = 9.1883744378936910e+01;
ref.trace_pix_sd = 1.2131746538666924e-01;
ref.trace_sum_thg = 1.7447704872022632e+02;
ref.trace_pix_thg = 5.0008159733214996e-01;
ref.trace_sum_xsfg = 1.0500772433398529e+02;
ref.trace_pix_xsfg = 2.4322002276486010e-01;
ref.trace_sum_xdfg = 8.4751794713382878e+01;
ref.trace_pix_xdfg = 2.4334262717108948e-01;
ref.trace_sum_xpg = 9.2197798726596929e+01;
ref.trace_pix_xpg = 1.5149574146768879e-01;
ref.guess_energy = 1.1998768242198267e+01;
ref.guess_G_shg = 9.3378347789290758e-02;
ref.pcgpa_G_shg = 1.7918178572270654e-02;
ref.pcgpa_G_pg = 3.8215012229370136e-04;
ref.pcgpa_G_tg1 = 3.8215024887233555e-04;
ref.pcgpa_G_xsfg = 4.9344811427909368e-05;
ref.pcgpa_G_xpg = 3.4079247550072947e-04;
ref.copra_global_G_shg = 6.3155240549185143e-02;
ref.copra_global_G_pg = 2.9939846141569977e-02;
ref.copra_global_G_tg1 = 2.9939541170440814e-02;
ref.copra_global_G_sd = 4.6448701866855499e-02;
ref.copra_global_G_thg = 6.9615298270462700e-02;
ref.copra_global_G_xdfg = 2.9141115617885599e-02;
ref.copra_local_G_shg = 7.1865714643170181e-02;
ref.copra_local_G_pg = 1.3254726072189867e-02;
ref.copra_local_G_sd = 1.6549634941436228e-02;
ref.copra_local_G_thg = 8.0405071955714350e-02;
ref.copra_local_G_xpg = 8.2410558496669468e-03;
ref.par_fwhm_t = 3.7337861560935856e+01;
ref.par_fwhm_tl = 2.0700216678634426e+01;
ref.par_fwhm_f = 1.0201303474921972e-02;
ref.par_wl_center = 7.9989060624025774e+02;
ref.par_fwhm_wl = 2.1656638675371141e+01;
ref.par_gdd = 4.5185012882436416e+02;
ref.par_tod = 1.4043320108637529e+03;
ref.field_error_twin = 1.0000000004127367e+00;
ref.alias_fix = 1.0000000000000027e+00;
ref.norm_re30 = 8.6248655504925109e-01;
ref.norm_im30 = 2.9324379929106487e-01;
ref.wl_first = 3.7063754766924592e+02;
ref.wl_last = 4.3639110066113966e+02;
ref.raw_sum = 9.6370091247831601e+02;
ref.bg_edge_sum = 9.6176398642047093e+02;
ref.bg_corner_sum = 9.6370059019916528e+02;
ref.delay_center = 1.0000000000000002e+00;
ref.freq_center = 7.4917358101038611e-01;
ref.auto_N = 2.5600000000000000e+02;
ref.auto_dt = 3.4674711701365619e+00;
ref.auto_fill = 2.5910453351068996e-01;
ref.regrid_sum = 1.5870931397186752e+02;
ref.regrid_pix = 2.1524481688448183e-01;
ref.regrid_dev = 1.0625455835193269e+00;
ref.sym_pix = 4.4632625850455673e-02;
ref.edge_fraction = 1.0016333693193153e+00;
ref.marginal_overlap = 1.0000000000000000e+00;
ref.noise_rms = 6.6980928073000134e-03;
ref.setup_N = 2.5600000000000000e+02;
ref.setup_dt = 3.3792225894793577e+00;
ref.setup_f0 = 7.4913841417456484e-01;
ref.setup_tau0 = 9.9571171858759078e-01;
ref.lowpass_pix = 3.5706911813954554e+02;
ref.lowpass_abs = 8.0750943742505784e+04;
ref.corner_sum = 7.7917543540256956e+04;
ref.median_sum = 7.9592530082887737e+04;
ref.auto_threshold = 2.2616152108763970e-04;
ref.thr_sum = 1.5868395169244411e+02;
ref.find_found = 2.0000000000000000e+00;
ref.find_lo = 3.7925608011444922e+02;
ref.find_hi = 4.2575107296137338e+02;
ref.find_w1 = 3.5600858369098717e+02;
ref.find_w2 = 4.4899856938483549e+02;
ref.find_others = 1.0000000000000000e+00;
ref.wide_N = 2.5600000000000000e+02;
ref.wide_dt = 3.3486925327548813e+00;
ref.wide_f0 = 7.4908531877598472e-01;
ref.wide_tau0 = 9.9895413687825219e-01;
ref.fit_tau0 = 1.2083494383343147e+01;
ref.fit_G = 1.0021687456452852e+00;
ref.clean_base = 5.0126690543250078e-02;
ref.clean_sum = 4.5148729361677987e+01;
ref.clean_lo = 7.4226918798665179e+02;
ref.clean_hi = 8.5750834260289207e+02;
ref.applyspec_re = 7.9642026651689202e-01;
ref.applyspec_im = 1.4051345821806780e-03;
ref.guess_spec_re = 9.9999999999999989e-01;
ref.copra_spec_G_pg = 5.3389328132484912e-02;
ref.pcgpa_spec_G_shg = 1.1376611209836142e-02;
%#SELFTEST-END
end
