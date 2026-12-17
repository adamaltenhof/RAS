function acq = read_acqus(folder)
%READ_ACQUS  Read acquisition parameters from a Bruker experiment folder.
%
%   acq = read_acqus('Exp_2D/100')
%
%   acq.par     every ##$ parameter in acqus, under its Bruker name
%               (arrays such as D, P, L are vectors: D(1) is Bruker D0)
%   acq.dwell   dwell time in s (1/SW_h)
%   acq.sw      spectral width in Hz (SW_h)
%   acq.td      TD (number of stored points, real + imaginary)
%   acq.D       delays in s,  acq.D(n+1) = Bruker Dn
%   acq.P       pulses in s,  acq.P(n+1) = Bruker Pn (acqus stores us)
%   acq.L       loop counters, acq.L(n+1) = Bruker Ln
%   acq.pulprog pulse program name
%   acq.vdlist  variable delays in s from the folder's vdlist file ([] if none)
%   acq.folder  the folder read
%
%   Times are in seconds. Use a sequence-specific function (e.g.
%   wcpmg_echo_times) for derived timings such as echo times.

fname = fullfile(folder, 'acqus');
if ~isfile(fname)
    error('read_acqus:missing', 'No acqus file in %s.', folder);
end
txt = fileread(fname);
par = struct();
% Each record: ##$NAME= value, where value may continue on following lines.
recs = regexp(txt, '##\$([A-Za-z0-9_]+)=\s*(.*?)(?=\n##|\n\$\$|$)', 'tokens');
for r = recs
    name = r{1}{1};
    val = strtrim(r{1}{2});
    arr = regexp(val, '^\((\d+)\.\.(\d+)\)\s*(.*)$', 'tokens', 'once');
    if ~isempty(arr)                        % array: (0..63) followed by values
        body = strtrim(arr{3});
        if startsWith(body, '<')
            v = regexp(body, '<([^>]*)>', 'tokens');
            par.(name) = [v{:}];            % cell of strings
        else
            par.(name) = sscanf(body, '%f')';
        end
    elseif startsWith(val, '<')
        par.(name) = regexprep(val, '^<(.*)>$', '$1');
    else
        num = str2double(val);
        if isnan(num), par.(name) = val; else, par.(name) = num; end
    end
end

acq.par = par;
acq.folder = folder;
acq.sw = par.SW_h;
acq.dwell = 1 / par.SW_h;
acq.td = par.TD;
acq.D = getf(par, 'D');
acq.P = getf(par, 'P') * 1e-6;              % acqus stores pulse lengths in us
acq.L = getf(par, 'L');
acq.pulprog = getf(par, 'PULPROG');

vdfile = fullfile(folder, 'vdlist');
if isfile(vdfile)
    acq.vdlist = read_vdlist(vdfile);
else
    acq.vdlist = [];
end
end

% ------------------------------------------------------------------------
function v = getf(s, name)
if isfield(s, name), v = s.(name); else, v = []; end
end

% ------------------------------------------------------------------------
function t = read_vdlist(fname)
% One delay per line; plain numbers are seconds, suffixes u/m/s are allowed.
lines = strtrim(regexp(fileread(fname), '\r?\n', 'split'));
lines = lines(~cellfun(@isempty, lines));
t = zeros(numel(lines), 1);
scale = struct('u', 1e-6, 'm', 1e-3, 's', 1);
for k = 1:numel(lines)
    tok = regexp(lines{k}, '^([-+0-9.eE]+)\s*([ums]?)$', 'tokens', 'once');
    if isempty(tok)
        error('read_acqus:vdlist', '%s line %d: cannot read "%s".', fname, k, lines{k});
    end
    t(k) = str2double(tok{1});
    if ~isempty(tok{2}), t(k) = t(k) * scale.(tok{2}); end
end
end
