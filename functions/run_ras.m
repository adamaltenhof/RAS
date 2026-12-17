function result = run_ras(yamlfile, opts)
%RUN_RAS  Run a 2D RAS fit described by a YAML parameter file.
%
%   result = run_ras('Exp_2D/35Cl_xyla-isox_WCPMG-IR_R1.yaml')
%   result = run_ras(file, 'Plot', false, 'Save', false)
%   run_ras(file, 'CheckOnly', true)     % only validate the parameter file
%
%   The YAML file holds the analysis choices (see the example folders). Facts about the
%   experiment come from the Bruker folder named by `data`: dwell time (read_acqus), IR delays
%   (vdlist) and CPMG echo times (wcpmg_echo_times). A file with a `simulation:` block runs
%   the simulated R2 case instead.
%
%   Saves <id>_result.mat next to the YAML file, containing the spectra, the axes, the
%   parameters, the Bruker facts used, the git commit and the date.

arguments
    yamlfile
    opts.Plot (1,1) logical = true
    opts.Save (1,1) logical = true
    opts.CheckOnly (1,1) logical = false
end

if ~(ischar(yamlfile) || (isstring(yamlfile) && isscalar(yamlfile)))
    error('run_ras:file', 'Give the parameter file as a text path.');
end
yamlfile = char(yamlfile);
p = read_yaml(yamlfile);
folder = fileparts(yamlfile);
if isempty(folder), folder = '.'; end
validate(p, yamlfile);
if opts.CheckOnly, result = p; return, end

settings = {'Alpha', p.alpha, 'Lambda', p.lambda, ...
            'RateMin', p.rates.min, 'RateMax', p.rates.max, 'NumRates', p.rates.n};
acq = [];

if isfield(p, 'simulation')
    % ---- simulated two-site R2 (Sim_2D) ----
    s = p.simulation;
    L = load(fullfile(folder, p.input.file));
    sys = L.(p.input.var);
    rng(s.seed, 'twister');
    [RAS, kernel, relax, sys] = Sim_TSVD_R2_RAS_v4(sys, settings{:}, ...
        'Noise', s.noise, 'T2A', s.t2.A, 'T2B', s.t2.B, 'NumEchoes', s.echoes, ...
        'EchoSize', s.echo_size, 'Dwell', s.dwell, 'PCAComponents', s.pca_components);
else
    % ---- experimental R1 or R2 ----
    acq = read_acqus(fullfile(folder, num2str(p.data)));
    L = load(fullfile(folder, p.input.file));
    sys.Spec = L.(p.input.var);
    ndelays = size(sys.Spec, 2);
    switch p.kind
        case 'R1'
            sys.tau = acq.vdlist;
            if numel(sys.tau) ~= ndelays
                error('run_ras:delays', '%s: vdlist has %d delays but %s has %d columns.', ...
                    yamlfile, numel(sys.tau), p.input.file, ndelays);
            end
            [RAS, kernel, relax, sys] = TSVD_R1_RAS_v4(sys, settings{:}, 'Dwell', acq.dwell);
        case 'R2'
            if ~contains(lower(acq.pulprog), 'wcpmg')
                error('run_ras:pulprog', ['%s: echo times are only known for WCPMG pulse ' ...
                    'programs; this dataset used %s.'], yamlfile, acq.pulprog);
            end
            sys.tau = wcpmg_echo_times(acq, ndelays);
            [RAS, kernel, relax, sys] = TSVD_R2_RAS_v4(sys, settings{:}, 'Dwell', acq.dwell);
    end
end

% ---- separated spectra, one per named component ----
names = fieldnames(p.components);
comp = struct();
for k = 1:numel(names)
    c = p.components.(names{k});
    comp.(names{k}).label = c.label;
    comp.(names{k}).rows = c.rows;
    comp.(names{k}).spectrum = sum(RAS.spec(c.rows(1):c.rows(2), :), 1);
end

result.id = p.id;
result.params = p;
result.yaml_text = fileread(yamlfile);
result.settings = kernel.settings;
result.acq = acq;
result.spec = RAS.spec;
result.R = kernel.R;
result.Frequency = sys.Frequency;
result.taus = relax.taus;
result.r = kernel.r;
result.components = comp;
result.git = git_state(folder);
result.date = char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss'));
result.matlab = version;

if opts.Plot, plot_result(result, p); end
if opts.Save
    out = fullfile(folder, [p.id '_result.mat']);
    save(out, '-struct', 'result', '-v7');
    fprintf('Saved %s\n', out);
end
end

% ------------------------------------------------------------------------
function validate(p, f)
need = {'id', 'nucleus', 'sample', 'experiment', 'kind', 'input', 'alpha', 'lambda', ...
        'rates', 'components'};
if ~isfield(p, 'simulation'), need{end+1} = 'data'; end
missing = need(~isfield(p, need));
if ~isempty(missing)
    error('run_ras:missing', '%s: missing field(s): %s.', f, strjoin(missing, ', '));
end
[~, stem] = fileparts(f);
if ~strcmp(p.id, stem)
    error('run_ras:id', '%s: id "%s" must equal the file name "%s".', f, p.id, stem);
end
if isempty(regexp(p.id, '^[A-Za-z0-9_-]+$', 'once'))
    error('run_ras:id', '%s: id may only contain letters, digits, - and _.', f);
end
if ~any(strcmp(p.kind, {'R1', 'R2'}))
    error('run_ras:kind', '%s: kind must be R1 or R2, not "%s".', f, p.kind);
end
if isfield(p, 'simulation') && ~strcmp(p.kind, 'R2')
    error('run_ras:kind', '%s: only R2 simulations are supported.', f);
end
for k = fieldnames(p.components)'
    c = p.components.(k{1});
    if ~isfield(c, 'rows') || numel(c.rows) ~= 2 || ~isfield(c, 'label')
        error('run_ras:components', '%s: component %s needs rows: [first, last] and a label.', f, k{1});
    end
    if c.rows(1) < 1 || c.rows(2) > p.rates.n || c.rows(1) > c.rows(2)
        error('run_ras:components', '%s: component %s rows must lie within 1..%d.', f, k{1}, p.rates.n);
    end
end
end

% ------------------------------------------------------------------------
function g = git_state(folder)
[st, sha] = system(sprintf('git -C "%s" rev-parse HEAD', folder));
if st ~= 0, g = struct('commit', '', 'dirty', true); return, end
[~, dirty] = system(sprintf('git -C "%s" status --porcelain', folder));
g = struct('commit', strtrim(sha), 'dirty', ~isempty(strtrim(dirty)));
end

% ------------------------------------------------------------------------
function plot_result(r, p)
name = sprintf('%s %s RAS, %s (%s)', p.nucleus, p.kind, p.sample, p.experiment);
figure('Name', r.id);
subplot(1, 2, 1);
s = r.spec;
contour(r.Frequency, r.R, s, linspace(0, max(s, [], 'all'), 30));
set(gca, 'XDir', 'reverse', 'YScale', 'log', 'TickDir', 'out', 'FontSize', 14, 'FontName', 'Arial');
xlabel('Frequency (kHz)');
if isfield(p, 'simulation'), ylabel([p.kind ' (ms^{-1})']); else, ylabel([p.kind ' (s^{-1})']); end
title('RAS spectrum', 'FontSize', 11);
sgtitle(name, 'Interpreter', 'none', 'FontSize', 12);
subplot(1, 2, 2); hold on
names = fieldnames(r.components);
for k = 1:numel(names)
    c = r.components.(names{k});
    plot(r.Frequency, c.spectrum, 'DisplayName', sprintf('%s (rows %d:%d)', c.label, c.rows));
end
hold off
legend('Location', 'northoutside'); xlabel('Frequency (kHz)');
set(gca, 'XDir', 'reverse', 'TickDir', 'out', 'FontSize', 14, 'FontName', 'Arial');
title('Separated spectra', 'FontSize', 11);
end
