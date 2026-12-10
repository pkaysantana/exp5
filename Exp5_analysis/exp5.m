function exp5(src)
%EXP5  Experiment 5 (Mg + HCl): every plot and fitted number from one file.
%
%   exp5                 use Exp5_lab_day.xlsx if it is next to this file or one
%                        folder up; otherwise runs.csv and the files in data/
%   exp5('C:\...\Exp5_lab_day.xlsx')   use the workbook at that path
%   exp5('csv')          use runs.csv and data/ even if a workbook is present
%   exp5('demo')         build a synthetic data set in demo/ and analyse that
%
%   Output, in out/ next to this file (300 dpi PNG, white background):
%     pt_<run>.png       p(H2) against time with the best-fit line, one per run
%     pt_all_<n>.png     the same plots six to a page, panels (a), (b), ...
%     order_H.png        ln nu0 against ln[H+]
%     order_S.png        ln nu0 against ln S
%     arrhenius.png      ln k against 1/T
%     results.txt        every fitted number with its 95 % limit
%     figure_data.txt    the numbers each figure caption needs
%     table_rates.csv    [H+], S, T and nu0 for all runs
%
%   From the workbook, the fit window of each run is the one shown on the
%   Runs sheet, so these figures match the workbook's numbers. From
%   runs.csv, the window is t_lo to t_hi, or automatic if those are blank.
%   Every gradient is printed with its 95 % limits (t x standard error),
%   which is what cftool reports, so any line can be confirmed there.
%
%   runs.csv columns: run, file, HCl_M, length_mm, width_mm, T_C, series
%   (any of H, S, T), t_lo, t_hi.
%
%   No toolboxes needed. Written to run in MATLAB and in GNU Octave.

if nargin < 1, src = ''; end

cfg.R      = 8.314462618;  % J K^-1 mol^-1
cfg.pmax   = 200;          % torr above the starting pressure; data beyond the safety limit are not fitted
cfg.pcap_per_M = 200;      % automatic windows stop at this many torr per mol dm^-3 of HCl
                           % above the baseline (25 torr at 0.125 M, 50 at 0.25 M, 100 at
                           % 0.5 M), so every run is fitted over the same fraction of acid
                           % used. Set to Inf to switch the cap off.
cfg.rise   = 2;            % torr above baseline that marks the start of the reaction in the plots
cfg.pcol   = 0;            % pressure column in the data; 0 = last column
cfg.cal_mm = 0.02;         % 95 % limit on one caliper reading / mm  (CHECK yours)
cfg.rel_c  = 0.005;        % relative 95 % limit on [HCl]            (CHECK glassware)
cfg.annotate = true;       % write the conditions and nu0 inside each p-t plot
cfg.book   = 'Exp5_lab_day.xlsx';

here = fileparts(mfilename('fullpath'));
if isempty(here), here = pwd; end
truth = []; base = here; xfile = '';
if strcmpi(src, 'demo')
    base = fullfile(here, 'demo');
    truth = make_demo(base);
elseif strcmpi(src, 'csv')
    % runs.csv route
elseif numel(src) > 5 && any(strcmpi(src(end-4:end), {'.xlsx', '.xlsm'}))
    xfile = src;
    if ~exist(xfile, 'file'), error('exp5:nobook', 'Cannot find %s', xfile); end
elseif exist('readcell') %#ok<EXIST>
    cand = {fullfile(here, cfg.book), fullfile(here, '..', cfg.book)};
    for i = 1:numel(cand)
        if exist(cand{i}, 'file'), xfile = cand{i}; break, end
    end
end
if isempty(truth) && ~exist(fullfile(base, 'data'), 'dir'), mkdir(fullfile(base, 'data')); end
outdir = fullfile(base, 'out');
if ~exist(outdir, 'dir'), mkdir(outdir); end
fid = fopen(fullfile(outdir, 'results.txt'), 'w');
out(fid, 'Experiment 5 analysis\n');
if ~isempty(truth)
    out(fid, 'DEMO: synthetic data. True values: a = %g, b = %g, Ea = %.1f kJ/mol, k(25 C) = %.4g\n', ...
        truth.a, truth.b, truth.Ea/1e3, truth.k25);
end

% ------------------------------------------------------------ load the runs
runs = [];
if ~isempty(xfile)
    try
        runs = load_workbook(fid, xfile, cfg);
    catch err
        out(fid, 'Could not read the workbook (%s). Falling back to runs.csv.\n', err.message);
        runs = [];
    end
    if isempty(runs) && ~exist(fullfile(base, 'runs.csv'), 'file')
        out(fid, 'No runs with data in the workbook yet.\n'); fclose(fid); return
    end
end
if isempty(runs)
    runs = load_csv(fid, base, cfg);
end
if isempty(runs), out(fid, '\nNo runs to analyse yet.\n'); fclose(fid); return, end

% ---------------------------------------------------------- initial rates
out(fid, '\n1. Initial rates (straight-line fit to the steep section of p against t)\n');
out(fid, '%-6s %8s %8s %7s %9s %11s %11s %7s %9s %6s %8s\n', 'run', '[HCl]/M', 'S/mm2', 'T/C', ...
    'window/s', 'nu0/torr s-1', '95% limit', 'R^2', 'rise/torr', 'n', 'vs max30');
keep = false(numel(runs), 1);
for i = 1:numel(runs)
    r = runs(i);
    t = r.t; p = r.p;
    p0 = baseline(t, p);
    [i1, i2, smax] = auto_window(t, p, p0, cfg.pmax, cfg.pcap_per_M * r.HCl_M);
    mark = ' ';
    if ~isnan(r.t_lo) && ~isnan(r.t_hi)
        sel = find(t >= r.t_lo & t <= r.t_hi & p - p0 <= cfg.pmax);
        mark = '*';
    else
        sel = (i1:i2)';
    end
    if numel(sel) < 5
        out(fid, '%-6s skipped: fewer than 5 points in the fit window\n', r.run); continue
    end
    f = linfit(t(sel), p(sel));
    runs(i).S = 2 * r.length_mm * r.width_mm;
    runs(i).nu = f.m; runs(i).lnu = f.lm; runs(i).fit = f;
    runs(i).sel = sel; runs(i).p0 = p0;
    keep(i) = true;
    out(fid, '%-6s %8.4f %8.1f %7.2f %4.0f-%-4.0f%s %11.4f %11.4f %7.4f %4.0f-%-4.0f %6d %8.2f\n', r.run, r.HCl_M, ...
        runs(i).S, r.T_C, t(sel(1)), t(sel(end)), mark, f.m, f.lm, f.r2, p(sel(1)) - p0, p(sel(end)) - p0, numel(sel), f.m / smax);
end
out(fid, ['  window marked * came from the workbook or runs.csv; the others were chosen automatically (check them by eye)\n' ...
          '  and stop %g torr per mol dm^-3 of HCl above the baseline.\n' ...
          '  rise = pressure above the baseline at the two ends of the window.\n' ...
          '  vs max30 = fitted slope / steepest 30 s slope; well below 1 means the window includes curved data.\n'], cfg.pcap_per_M);
runs = runs(keep);
if isempty(runs), out(fid, '\nNo runs to analyse yet.\n'); fclose(fid); return, end
write_rate_table(fullfile(outdir, 'table_rates.csv'), runs);
pt_figures(runs, outdir, cfg);

% ------------------------------------------------------------- order in H+
isH = has_series(runs, 'H'); isS = has_series(runs, 'S'); isT = has_series(runs, 'T');
a = NaN; b = NaN; fH = []; fS = []; fT = [];
out(fid, '\n2. Order with respect to [H+]: ln(nu0) against ln[H+]   (%d runs)\n', sum(isH));
if sum(isH) >= 3
    fH = linfit(log([runs(isH).HCl_M]), log([runs(isH).nu]));
    b = fH.m; report_line(fid, 'b', fH);
    report_integer(fid, 'b', fH);
    spread(fid, 'S(Mg)', [runs(isH).S], 'mm2');
    spread(fid, 'T', [runs(isH).T_C], 'C');
    line_figure(log([runs(isH).HCl_M]), log([runs(isH).nu]), fH, 'ln([H^+] / mol dm^{-3})', ...
        'ln(\nu_0 / torr s^{-1})', 'gradient b', fullfile(outdir, 'order_H.png'), cfg);
else
    out(fid, '   needs at least 3 runs in the H series.\n');
end

% -------------------------------------------------------------- order in S
out(fid, '\n3. Order with respect to S(Mg): ln(nu0) against ln(S)   (%d runs)\n', sum(isS));
if sum(isS) >= 3
    fS = linfit(log([runs(isS).S]), log([runs(isS).nu]));
    a = fS.m; report_line(fid, 'a', fS);
    report_integer(fid, 'a', fS);
    spread(fid, '[HCl]', [runs(isS).HCl_M], 'M');
    spread(fid, 'T', [runs(isS).T_C], 'C');
    line_figure(log([runs(isS).S]), log([runs(isS).nu]), fS, 'ln(S_{Mg} / mm^2)', ...
        'ln(\nu_0 / torr s^{-1})', 'gradient a', fullfile(outdir, 'order_S.png'), cfg);
else
    out(fid, '   needs at least 3 runs in the S series.\n');
end

% ---------------------------------------------------- rate constants and Ea
kunit = '';
if isnan(a) || isnan(b)
    out(fid, '\n4. Rate constants: need both orders first.\n');
else
    ai = round(a); bi = round(b);
    kunit = sprintf('torr s^-1 mm^%d (mol dm^-3)^%d', -2 * ai, -bi);
    out(fid, '\n4. Rate constants k = nu0 / (S^a [H+]^b) with a = %d, b = %d;  units of k and A: %s\n', ai, bi, kunit);
    for i = 1:numel(runs)
        r = runs(i);
        runs(i).k = r.nu / (r.S^ai * r.HCl_M^bi);
        relS = sqrt((cfg.cal_mm / r.length_mm)^2 + (cfg.cal_mm / r.width_mm)^2);
        runs(i).lk = runs(i).k * sqrt((r.lnu / r.nu)^2 + (ai * relS)^2 + (bi * cfg.rel_c)^2);
    end
    out(fid, '%-6s %7s %12s %12s   (limit combines nu0 fit, calipers %.2f mm, [HCl] %.1f %%)\n', 'run', 'T/C', 'k', '95% limit', ...
        cfg.cal_mm, 100 * cfg.rel_c);
    for i = 1:numel(runs)
        out(fid, '%-6s %7.2f %12.5g %12.2g   %s\n', runs(i).run, runs(i).T_C, runs(i).k, runs(i).lk, runs(i).series);
    end
    Tref = min([runs.T_C]);
    atref = abs([runs.T_C] - Tref) < 0.5;
    kk = [runs(atref).k]; n = numel(kk);
    if n >= 2
        out(fid, '   all %d runs within 0.5 C of %.1f C: mean k = %.5g, std = %.2g', n, Tref, mean(kk), std(kk));
        out(fid, ';  handout limit std/sqrt(n-1) x t(row n) = %.2g\n', std(kk) / sqrt(n - 1) * tcrit(n));
    end

    out(fid, '\n5. Arrhenius plot: ln k against 1/T   (%d runs)\n', sum(isT));
    if sum(isT) >= 3
        x = 1 ./ ([runs(isT).T_C] + 273.15); y = log([runs(isT).k]);
        fT = linfit(x, y);
        Ea = -cfg.R * fT.m; lEa = cfg.R * fT.lm; A = exp(fT.c);
        out(fid, '   slope = %.1f +/- %.1f K     intercept ln A = %.2f +/- %.2f     R^2 = %.4f\n', fT.m, fT.lm, fT.c, fT.lc, fT.r2);
        out(fid, '   Ea = -R x slope = %.1f +/- %.1f kJ mol^-1\n', Ea / 1e3, lEa / 1e3);
        out(fid, '   A  = exp(intercept) = %.3g,  limit A x (limit on ln A) = %.2g   [%s]\n', A, A * fT.lc, kunit);
        out(fid, '        (equivalently A lies between %.2g and %.2g)\n', exp(fT.c - fT.lc), exp(fT.c + fT.lc));
        spread(fid, 'S(Mg)', [runs(isT).S], 'mm2');
        spread(fid, '[HCl]', [runs(isT).HCl_M], 'M');
        yl = sprintf('ln(k / torr s^{-1} mm^{%d} (mol dm^{-3})^{%d})', -2 * ai, -bi);
        line_figure(1e3 * x, y, linfit(1e3 * x, y), '10^3 K / T', yl, 'gradient / 10^3 K', fullfile(outdir, 'arrhenius.png'), cfg);
    else
        out(fid, '   needs at least 3 runs in the T series.\n');
    end
end
write_figure_data(fullfile(outdir, 'figure_data.txt'), runs, fH, fS, fT, kunit, cfg);
out(fid, '\nFigures and tables are in %s\n', outdir);
fclose(fid);


% =========================================================================
function out(fid, varargin)
fprintf(varargin{:});
fprintf(fid, varargin{:});


function r = blank_run()
r = struct('run', '', 'file', '', 'HCl_M', NaN, 'length_mm', NaN, 'width_mm', NaN, 'T_C', NaN, ...
    'series', '', 't_lo', NaN, 't_hi', NaN, 'S', NaN, 'nu', NaN, 'lnu', NaN, 'fit', [], 't', [], 'p', [], ...
    'sel', [], 'p0', NaN, 'k', NaN, 'lk', NaN);


function tf = has_series(runs, letter)
tf = false(1, numel(runs));
for i = 1:numel(runs)
    tf(i) = ~isempty(strfind(upper(runs(i).series), letter));
end


function report_line(fid, name, f)
out(fid, '   slope %s = %.3f +/- %.3f (95 %%; bounds %.3f to %.3f)   intercept = %.3f +/- %.3f   R^2 = %.4f\n', ...
    name, f.m, f.lm, f.m - f.lm, f.m + f.lm, f.c, f.lc, f.r2);
out(fid, '   %d points, so t = %.3f on %d degree(s) of freedom\n', f.n, tcrit(f.n - 2), f.n - 2);


function report_integer(fid, name, f)
ni = round(f.m);
if abs(f.m - ni) <= f.lm, w = 'inside'; else, w = 'OUTSIDE'; end
out(fid, '   nearest integer %s = %d, which is %s the 95 %% bounds\n', name, ni, w);


function spread(fid, name, v, unit)
out(fid, '   held constant: %s = %.4g to %.4g %s (spread %.1f %%)\n', name, min(v), max(v), unit, ...
    100 * (max(v) - min(v)) / mean(v));


function f = linfit(x, y)
% Unweighted least-squares line y = m x + c with 95 % limits on m and c.
x = x(:); y = y(:); n = numel(x);
xm = mean(x); ym = mean(y); Sxx = sum((x - xm).^2);
f.m = sum((x - xm) .* (y - ym)) / Sxx;
f.c = ym - f.m * xm;
f.n = n;
res = y - (f.m * x + f.c);
if n > 2
    s = sqrt(sum(res.^2) / (n - 2));
    tt = tcrit(n - 2);
    f.lm = tt * s / sqrt(Sxx);
    f.lc = tt * s * sqrt(1 / n + xm^2 / Sxx);
else
    f.lm = NaN; f.lc = NaN;
end
f.r2 = 1 - sum(res.^2) / sum((y - ym).^2);


function t = tcrit(dof)
% Two-sided 95 % Student t value (no Statistics Toolbox needed).
x = betaincinv(0.05, dof / 2, 0.5);
t = sqrt(dof * (1 / x - 1));


function p0 = baseline(t, p)
% Starting pressure: mean of the readings in the first 15 s of the file.
i = t < t(1) + 15;
if any(i), p0 = mean(p(i)); else, p0 = p(1); end


function [i1, i2, smax] = auto_window(t, p, p0, pmax, pcap)
% Steepest sustained section: find the 30 s window with the largest slope.
% The fit starts where 30 s windows first come within 10 % of that slope and
% runs on to the pressure cap, stopping early only if the slope falls by
% more than 25 % (a plateau or a leak).
% Windows may not end more than pmax, nor more than pcap, above the baseline,
% so a sensor that reads absolute pressure is handled the same way as one
% that starts at zero. If the cap leaves no window on the steep part (a fast
% run), a 15 s window is tried, and after that the cap is dropped.
n = numel(t);
dt = median(diff(t));
w30 = max(5, round(30 / dt));
if n < w30 + 2
    i1 = 1; i2 = n; q = polyfit(t, p, 1); smax = q(1); return
end
top = p0 + min(pmax, pcap);
sref = max(window_slopes(t, p, w30, p0 + pmax));
wsec = [30 15 30]; tops = [top top p0 + pmax];
for j = 1:3
    w = max(5, round(wsec(j) / dt));
    s = window_slopes(t, p, w, tops(j));
    [smax, i0] = max(s);
    if smax >= 0.8 * sref, break, end
end
ns = numel(s);
lo = i0; while lo > 1 && s(lo - 1) >= 0.9 * smax, lo = lo - 1; end
hi = i0; while hi < ns && s(hi + 1) >= 0.75 * smax, hi = hi + 1; end
i1 = lo; i2 = hi + w - 1;


function s = window_slopes(t, p, w, top)
% Slope of every w-point window that ends at or below the pressure top.
ns = numel(t) - w + 1;
s = -inf(ns, 1);
for i = 1:ns
    if p(i + w - 1) <= top
        q = polyfit(t(i:i + w - 1), p(i:i + w - 1), 1);
        s(i) = q(1);
    end
end


% ================================================================ loading
function runs = load_csv(fid, base, cfg)
fn = fullfile(base, 'runs.csv');
out(fid, 'Source: %s and the files in data\n', fn);
if ~exist(fn, 'file'), error('exp5:noruns', 'Cannot find %s', fn); end
txt = strrep(fileread(fn), char(13), '');
lines = strsplit(txt, char(10));
lines = lines(~cellfun(@(s) isempty(strtrim(s)), lines));
head = lower(strtrim(strsplit(lines{1}, ',')));
names = {'run', 'file', 'hcl_m', 'length_mm', 'width_mm', 't_c', 'series', 't_lo', 't_hi'};
col = zeros(1, numel(names));
for j = 1:numel(names)
    k = find(strcmp(head, names{j}), 1);
    if isempty(k), error('exp5:header', 'runs.csv has no column called %s', names{j}); end
    col(j) = k;
end
runs = repmat(blank_run(), 0, 1);
for i = 2:numel(lines)
    c = strtrim(strsplit(lines{i}, ',', 'CollapseDelimiters', false));
    c(end + 1:numel(head)) = {''};
    r = blank_run();
    r.run = c{col(1)}; r.file = c{col(2)};
    r.HCl_M = str2double(c{col(3)}); r.length_mm = str2double(c{col(4)});
    r.width_mm = str2double(c{col(5)}); r.T_C = str2double(c{col(6)});
    r.series = c{col(7)};
    r.t_lo = str2double(c{col(8)}); r.t_hi = str2double(c{col(9)});
    f = fullfile(base, 'data', r.file);
    if isempty(r.file) || ~exist(f, 'file')
        out(fid, '%-6s skipped: no data file (%s)\n', r.run, r.file); continue
    end
    if any(isnan([r.HCl_M r.length_mm r.width_mm r.T_C]))
        out(fid, '%-6s skipped: concentration, ribbon size or temperature missing in runs.csv\n', r.run); continue
    end
    [r.t, r.p] = read_run(f, cfg.pcol);
    runs(end + 1, 1) = r; %#ok<AGROW>
end


function runs = load_workbook(fid, xfile, cfg)
% Reads the Runs sheet (rows 6 to 17) and the pasted data on each run sheet.
out(fid, 'Source: %s\n', xfile);
C = readcell(xfile, 'Sheet', 'Runs', 'Range', 'A6:Z17');
runs = repmat(blank_run(), 0, 1);
for i = 1:size(C, 1)
    name = C{i, 1};
    if ~ischar(name), name = char(string(name)); end %#ok<STRQUOT>
    name = strtrim(name);
    if isempty(name), continue, end
    r = blank_run();
    r.run = name; r.file = [name ' (sheet)'];
    r.HCl_M = cellnum(C{i, 7}); r.length_mm = cellnum(C{i, 10});
    r.width_mm = cellnum(C{i, 11}); r.T_C = cellnum(C{i, 13});
    s = '';
    if cellnum(C{i, 3}) == 1, s = [s 'H']; end %#ok<AGROW>
    if cellnum(C{i, 4}) == 1, s = [s 'S']; end %#ok<AGROW>
    if cellnum(C{i, 5}) == 1, s = [s 'T']; end %#ok<AGROW>
    r.series = s;
    r.t_lo = cellnum(C{i, 18}); r.t_hi = cellnum(C{i, 19});
    M = readmatrix(xfile, 'Sheet', name, 'Range', 'A6:D520');
    [t, p] = matrix_tp(M, cfg.pcol);
    if numel(t) < 10
        out(fid, '%-6s skipped: no data pasted on its sheet\n', name); continue
    end
    if any(isnan([r.HCl_M r.length_mm r.width_mm r.T_C]))
        out(fid, '%-6s skipped: ribbon size or bath temperature missing on the Runs sheet\n', name); continue
    end
    r.t = t; r.p = p;
    runs(end + 1, 1) = r; %#ok<AGROW>
end


function v = cellnum(x)
% A numeric scalar from a spreadsheet cell; anything else (blank, text) is NaN.
if isnumeric(x) && numel(x) == 1
    v = double(x);
else
    v = NaN;
end


function [t, p] = read_run(fn, pcol)
% Time in the first column, pressure in column pcol (0 = last column).
[d, nm, ext] = fileparts(fn); %#ok<ASGLU>
if any(strcmpi(ext, {'.xlsx', '.xls'}))
    if exist('readmatrix') %#ok<EXIST>
        M = readmatrix(fn);
    else
        M = xlsread(fn);
    end
else
    M = read_text_numbers(fn);
end
[t, p] = matrix_tp(M, pcol);
if numel(t) < 2, error('exp5:data', '%s: need a time column and a pressure column', fn); end


function [t, p] = matrix_tp(M, pcol)
t = []; p = [];
if isempty(M) || size(M, 2) < 2, return, end
M = M(~isnan(M(:, 1)), :);
M = M(:, ~all(isnan(M), 1));
if isempty(M) || size(M, 2) < 2, return, end
if pcol == 0 || pcol > size(M, 2), pcol = size(M, 2); end
t = M(:, 1); p = M(:, pcol);
ok = ~isnan(p); t = t(ok); p = p(ok);


function M = read_text_numbers(fn)
% Reads comma-, tab-, semicolon- or space-separated numbers, skipping header lines.
txt = strrep(fileread(fn), char(13), '');
lines = strsplit(txt, char(10));
rows = {}; nc = 0;
for i = 1:numel(lines)
    s = strtrim(regexprep(lines{i}, '[;\t ]+', ','));
    if isempty(s), continue, end
    v = str2double(strsplit(s, ','));
    if isnan(v(1)), continue, end
    rows{end + 1} = v; %#ok<AGROW>
    nc = max(nc, numel(v));
end
M = nan(numel(rows), nc);
for i = 1:numel(rows), M(i, 1:numel(rows{i})) = rows{i}; end


% ================================================================ writing
function write_rate_table(fn, runs)
f = fopen(fn, 'w');
fprintf(f, 'run,HCl_M,S_mm2,T_C,nu0_torr_per_s,nu0_95_limit,fit_from_s,fit_to_s,series\n');
for i = 1:numel(runs)
    r = runs(i);
    fprintf(f, '%s,%.5f,%.2f,%.2f,%.5f,%.5f,%.0f,%.0f,%s\n', r.run, r.HCl_M, r.S, r.T_C, r.nu, r.lnu, ...
        r.t(r.sel(1)), r.t(r.sel(end)), r.series);
end
fclose(f);


function write_figure_data(fn, runs, fH, fS, fT, kunit, cfg)
% The numbers a caption needs, figure by figure. The captions are yours to write.
letters = 'abcdefghijklmnopqrstuvwxyz';
f = fopen(fn, 'w');
fprintf(f, 'Numbers for the figure captions (gradient +/- 95 %% limit = half the width of the 95 %% bounds)\n\n');
fprintf(f, 'p(H2) against time: one file per run, and the same plots as panels in pt_all_<n>.png\n');
fprintf(f, 'y axis is pressure above the starting pressure; points before the reaction started are not shown.\n');
for i = 1:numel(runs)
    r = runs(i);
    fprintf(f, '  pt_%s.png  = pt_all_%d.png panel (%s): [HCl] = %.4f mol dm^-3, S = %.1f mm^2, T = %.1f C; ', r.run, ...
        ceil(i / 6), letters(i), r.HCl_M, r.S, r.T_C);
    fprintf(f, 'line fitted from %.0f to %.0f s (%d points); nu0 = %.4f +/- %.4f torr s^-1; R^2 = %.4f\n', ...
        r.t(r.sel(1)), r.t(r.sel(end)), numel(r.sel), r.nu, r.lnu, r.fit.r2);
end
if ~isempty(fH)
    fprintf(f, '\norder_H.png: gradient b = %.3f +/- %.3f, intercept = %.3f +/- %.3f, %d points\n', fH.m, fH.lm, fH.c, fH.lc, fH.n);
end
if ~isempty(fS)
    fprintf(f, 'order_S.png: gradient a = %.3f +/- %.3f, intercept = %.3f +/- %.3f, %d points\n', fS.m, fS.lm, fS.c, fS.lc, fS.n);
end
if ~isempty(fT)
    fprintf(f, 'arrhenius.png: gradient = %.1f +/- %.1f K, intercept ln A = %.2f +/- %.2f, %d points; ', fT.m, fT.lm, fT.c, fT.lc, fT.n);
    fprintf(f, 'Ea = %.1f +/- %.1f kJ mol^-1; k and A in %s\n', -cfg.R * fT.m / 1e3, cfg.R * fT.lm / 1e3, kunit);
end
fclose(f);


% ================================================================ figures
function s = pm_symbol()
% Plus-minus sign for figure text: TeX in MATLAB, plain characters in Octave.
if exist('OCTAVE_VERSION', 'builtin'), s = '+/-'; else, s = '\pm'; end


function s = value_pm(v, lim)
% Value and 95 % limit to the same number of decimal places (limit to 2 s.f.).
d = 4;
if isfinite(lim) && lim > 0, d = max(0, 1 - floor(log10(lim))); end
s = sprintf('%.*f %s %.*f', d, v, pm_symbol(), d, lim);


function h = new_fig(w, hgt)
h = figure('Visible', 'off', 'Color', 'w', 'Units', 'centimeters', 'Position', [1 1 w hgt]);
set(h, 'PaperUnits', 'centimeters', 'PaperPosition', [0 0 w hgt], 'PaperSize', [w hgt]);


function style_axes(ax, fs)
set(ax, 'Color', 'w', 'XColor', 'k', 'YColor', 'k', 'Box', 'on', 'FontSize', fs, 'LineWidth', 0.75);


function save_fig(h, fn)
try
    if exist('exportgraphics') %#ok<EXIST>
        exportgraphics(h, fn, 'Resolution', 300);
    else
        print(h, fn, '-dpng', '-r300');
    end
catch err
    fprintf('   (could not save %s: %s)\n', fn, err.message);
end
close(h);


function pt_figures(runs, outdir, cfg)
% One figure per run, then the same plots six to a page.
letters = 'abcdefghijklmnopqrstuvwxyz';
try
    for i = 1:numel(runs)
        h = new_fig(16, 10);
        draw_pt(runs(i), '', true, 10, cfg);
        save_fig(h, fullfile(outdir, sprintf('pt_%s.png', runs(i).run)));
    end
    n = numel(runs);
    for pg = 1:ceil(n / 6)
        idx = (pg - 1) * 6 + 1:min(pg * 6, n);
        h = new_fig(17, 23);
        for k = 1:numel(idx)
            subplot(3, 2, k);
            draw_pt(runs(idx(k)), sprintf('(%s) ', letters(idx(k))), false, 8, cfg);
        end
        save_fig(h, fullfile(outdir, sprintf('pt_all_%d.png', pg)));
    end
catch err
    fprintf('   (p-t figures stopped: %s)\n', err.message);
end


function draw_pt(r, prefix, with_legend, fs, cfg)
% p(H2) = pressure above the starting pressure, from just before the rise to
% the pressure peak. Points used in the fit are black; the others are grey.
t = r.t; y = r.p - r.p0;
[ymax, ipk] = max(y); %#ok<ASGLU>
i0 = find(y > cfg.rise, 1);
if isempty(i0), i0 = 1; end
tstart = max(t(1), t(i0) - 5);
idx = (1:numel(t))';
keep = t >= tstart & idx <= max(ipk, r.sel(end));
insel = false(size(t)); insel(r.sel) = true;
hs = []; lab = {};
rest = keep & ~insel;
if any(rest)
    hs(end + 1) = plot(t(rest), y(rest), 'o', 'Color', [0.55 0.55 0.55], 'MarkerSize', 3); hold on
    lab{end + 1} = 'data not used in the fit';
end
hs(end + 1) = plot(t(insel), y(insel), 'k.', 'MarkerSize', 7); hold on
lab{end + 1} = 'data used in the fit';
tt = [t(r.sel(1)) t(r.sel(end))];
hs(end + 1) = plot(tt, r.fit.m * tt + r.fit.c - r.p0, 'r-', 'LineWidth', 1.3);
lab{end + 1} = 'best-fit line';
style_axes(gca, fs);
xlim([tstart, max(t(keep)) + 0.02 * (max(t(keep)) - tstart) + 1]);
ytop = max(y(keep));
ylim([min(0, min(y(keep))) - 0.04 * ytop, 1.3 * ytop]);   % headroom for the text
xlabel('t / s', 'Color', 'k', 'FontSize', fs);
ylabel('p(H_2) / torr', 'Color', 'k', 'FontSize', fs);
if cfg.annotate
    s1 = sprintf('%s%s: %.3f mol dm^{-3} HCl, %.0f mm^2, %.1f ^{\\circ}C', prefix, strrep(r.run, '_', '\_'), r.HCl_M, r.S, r.T_C);
    s2 = sprintf('\\nu_0 = %s torr s^{-1}', value_pm(r.nu, r.lnu));
    text(0.04, 0.96, s1, 'Units', 'normalized', 'VerticalAlignment', 'top', 'FontSize', fs - 1, 'Color', 'k');
    text(0.04, 0.87, s2, 'Units', 'normalized', 'VerticalAlignment', 'top', 'FontSize', fs - 1, 'Color', 'k');
elseif ~isempty(prefix)
    text(0.04, 0.95, strtrim(prefix), 'Units', 'normalized', 'VerticalAlignment', 'top', 'FontSize', fs, 'Color', 'k');
end
if with_legend
    lg = legend(hs, lab, 'Location', 'southeast');
    set(lg, 'TextColor', 'k', 'Color', 'w', 'EdgeColor', 'k', 'FontSize', fs - 1);
end


function line_figure(x, y, f, xl, yl, gname, fn, cfg)
try
    h = new_fig(13, 9.5);
    h1 = plot(x, y, 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 6); hold on
    pad = 0.08 * (max(x) - min(x));
    xx = [min(x) - pad, max(x) + pad];
    h2 = plot(xx, f.m * xx + f.c, 'r-', 'LineWidth', 1.3);
    style_axes(gca, 10);
    xlabel(xl, 'Color', 'k', 'FontSize', 10); ylabel(yl, 'Color', 'k', 'FontSize', 10);
    if f.m > 0, loc = 'southeast'; ty = 0.95; else, loc = 'northeast'; ty = 0.12; end
    if cfg.annotate
        text(0.04, ty, sprintf('%s = %s', gname, value_pm(f.m, f.lm)), 'Units', 'normalized', ...
            'VerticalAlignment', 'top', 'FontSize', 9, 'Color', 'k');
    end
    lg = legend([h1 h2], {'data', 'best-fit line'}, 'Location', loc);
    set(lg, 'TextColor', 'k', 'Color', 'w', 'EdgeColor', 'k', 'FontSize', 9);
    save_fig(h, fn);
catch err
    fprintf('   (figure %s skipped: %s)\n', fn, err.message);
end


% ============================================================ demo data
function truth = make_demo(base)
% Synthetic runs from nu = k S^a [H+]^b with acid depletion, an induction
% period and logger noise. For checking the script only; not lab data.
truth.a = 1; truth.b = 1; truth.Ea = 17.2e3; truth.k25 = 0.0100;
R = 8.314462618; Vgas = 50e-6; Vliq = 10e-3; torr = 133.322368;
if ~exist(fullfile(base, 'data'), 'dir'), mkdir(fullfile(base, 'data')); end
%       HCl     length  width  T     series
plan = {0.2520, 20.10,  3.02,  25.0, 'HT'
        0.1260, 19.85,  3.02,  25.0, 'H'
        0.5040, 20.05,  3.01,  25.0, 'HS'
        0.5040, 13.30,  3.02,  25.0, 'S'
        0.5040, 26.60,  3.01,  25.0, 'S'
        0.5040, 33.40,  3.02,  25.1, 'S'
        0.2520, 19.95,  3.02,  30.1, 'T'
        0.2520, 20.00,  3.01,  35.0, 'T'
        0.2520, 20.15,  3.02,  40.0, 'T'
        0.2520, 19.90,  3.02,  45.1, 'T'};
f = fopen(fullfile(base, 'runs.csv'), 'w');
fprintf(f, 'run,file,HCl_M,length_mm,width_mm,T_C,series,t_lo,t_hi\n');
seed = 20261210;
for i = 1:size(plan, 1)
    c0 = plan{i, 1}; S = 2 * plan{i, 2} * plan{i, 3}; T = plan{i, 4} + 273.15;
    k = truth.k25 * exp(-truth.Ea / R * (1 / T - 1 / 298.15));
    pdep = (c0 * Vliq / 2) * R * T / Vgas / torr;      % torr when all the acid is used
    t = (0:299)'; p = zeros(size(t)); t0 = 45; dt = 0.05; pp = 0;
    for j = 2:numel(t)
        for q = 1:round(1 / dt)
            tn = t(j - 1) + q * dt;
            if tn > t0
                rate = k * S^truth.a * (c0 * max(1 - pp / pdep, 0))^truth.b * (1 - exp(-(tn - t0) / 4));
                pp = pp + rate * dt;
            end
        end
        p(j) = pp;
    end
    [z, seed] = lcg_normal(numel(t), seed);
    p = p + 0.3 * z;
    last = find(p > 185, 1); if isempty(last), last = numel(t); end
    name = sprintf('d%02d', i);
    g = fopen(fullfile(base, 'data', [name '.csv']), 'w');
    fprintf(g, 'Time,Channel 1,Pressure\nSeconds,mV,Torr\n');
    for j = 1:last, fprintf(g, '%d,%.2f,%.2f\n', t(j), 24.3, p(j)); end
    fclose(g);
    fprintf(f, '%s,%s.csv,%.4f,%.2f,%.2f,%.1f,%s,,\n', name, name, c0, plan{i, 2}, plan{i, 3}, plan{i, 4}, plan{i, 5});
end
fclose(f);


function [z, s] = lcg_normal(n, s)
% Reproducible standard normal numbers (Park-Miller generator + Box-Muller),
% identical in MATLAB and Octave.
u = zeros(2 * n, 1);
for i = 1:2 * n
    s = mod(16807 * s, 2147483647);
    u(i) = s / 2147483647;
end
z = sqrt(-2 * log(u(1:n))) .* cos(2 * pi * u(n + 1:end));
