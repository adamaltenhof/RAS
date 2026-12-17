function s = read_yaml(fname)
%READ_YAML  Read a RAS parameter file (a small subset of YAML) into a struct.
%
%   s = read_yaml('Exp_2D/R1.yaml')
%
%   Supported:
%     key: value                 scalars: numbers, true/false, null/~, strings
%     key:                       followed by an indented block = nested struct
%       sub: value
%     key: [1, 2, 3]             inline list (numbers -> row vector, else cell)
%     key: {a: 1, b: 2}          inline map (one level)
%     'quoted' or "quoted"       strings, kept as written
%     # comment                  full-line or after a value
%
%   Anything else (block lists "- x", anchors, multi-line strings, tabs,
%   duplicate keys, keys that are not valid MATLAB names) raises an error,
%   so a file is never silently misread.

text = fileread(fname);
lines = regexp(text, '\r?\n', 'split');
items = struct('indent', {}, 'key', {}, 'value', {}, 'lineno', {});
for n = 1:numel(lines)
    raw = lines{n};
    if contains(raw, sprintf('\t'))
        error('read_yaml:tab', '%s line %d: tabs are not allowed, use spaces.', fname, n);
    end
    ln = strip_comment(raw);
    if isempty(strtrim(ln)) || strcmp(strtrim(ln), '---')
        continue
    end
    indent = find(ln ~= ' ', 1) - 1;
    body = strtrim(ln);
    if startsWith(body, '- ') || strcmp(body, '-')
        error('read_yaml:unsupported', ...
            '%s line %d: block lists ("- item") are not supported, use [a, b].', fname, n);
    end
    tok = regexp(body, '^([^:\s][^:]*?)\s*:(\s+(.*))?$', 'tokens', 'once');
    if isempty(tok)
        error('read_yaml:syntax', '%s line %d: expected "key: value", got "%s".', fname, n, body);
    end
    items(end+1) = struct('indent', indent, 'key', strtrim(tok{1}), ...
                          'value', strtrim(tok{2}), 'lineno', n); %#ok<AGROW>
end
[s, k] = parse_block(items, 1, 0, fname);
if k <= numel(items)
    error('read_yaml:indent', '%s line %d: unexpected indentation.', fname, items(k).lineno);
end
end

% ------------------------------------------------------------------------
function [s, k] = parse_block(items, k, indent, fname)
s = struct();
while k <= numel(items) && items(k).indent >= indent
    it = items(k);
    if it.indent > indent
        error('read_yaml:indent', '%s line %d: unexpected indentation.', fname, it.lineno);
    end
    key = check_key(it.key, it.lineno, fname);
    if isfield(s, key)
        error('read_yaml:duplicate', '%s line %d: duplicate key "%s".', fname, it.lineno, key);
    end
    if isempty(it.value)
        if k < numel(items) && items(k+1).indent > indent
            [s.(key), k] = parse_block(items, k + 1, items(k+1).indent, fname);
        else
            s.(key) = [];          % "key:" with nothing below = null
            k = k + 1;
        end
    else
        s.(key) = parse_value(it.value, it.lineno, fname);
        k = k + 1;
    end
end
end

% ------------------------------------------------------------------------
function v = parse_value(str, lineno, fname)
if startsWith(str, '[')
    if ~endsWith(str, ']')
        error('read_yaml:syntax', '%s line %d: unclosed "[".', fname, lineno);
    end
    parts = split_flow(str(2:end-1), lineno, fname);
    vals = cellfun(@(p) parse_scalar(p, lineno, fname), parts, 'UniformOutput', false);
    if ~isempty(vals) && all(cellfun(@(x) isnumeric(x) && isscalar(x), vals))
        v = cell2mat(vals);
    else
        v = vals;
    end
elseif startsWith(str, '{')
    if ~endsWith(str, '}')
        error('read_yaml:syntax', '%s line %d: unclosed "{".', fname, lineno);
    end
    v = struct();
    for p = split_flow(str(2:end-1), lineno, fname)
        kv = regexp(p{1}, '^([^:]+?)\s*:\s+(.*)$', 'tokens', 'once');
        if isempty(kv)
            error('read_yaml:syntax', '%s line %d: expected "key: value" in {...}.', fname, lineno);
        end
        key = check_key(strtrim(kv{1}), lineno, fname);
        if isfield(v, key)
            error('read_yaml:duplicate', '%s line %d: duplicate key "%s".', fname, lineno, key);
        end
        v.(key) = parse_scalar(kv{2}, lineno, fname);
    end
else
    v = parse_scalar(str, lineno, fname);
end
end

% ------------------------------------------------------------------------
function parts = split_flow(str, lineno, fname)
% Split "a, b, 'c, d'" on commas outside quotes. Nested [] or {} are not supported.
if any(str == '[' | str == ']' | str == '{' | str == '}') && ~any(str == '''' | str == '"')
    error('read_yaml:unsupported', '%s line %d: nested [ ] or { } are not supported.', fname, lineno);
end
parts = {}; cur = ''; q = '';
for i = 1:numel(str)
    c = str(i);
    if isempty(q) && (c == '''' || c == '"') && opens_quote(str, i), q = c;
    elseif c == q, q = '';
    elseif isempty(q) && c == ','
        parts{end+1} = strtrim(cur); cur = ''; continue %#ok<AGROW>
    end
    cur(end+1) = c; %#ok<AGROW>
end
if ~isempty(q)
    error('read_yaml:syntax', '%s line %d: unclosed quote.', fname, lineno);
end
if ~isempty(strtrim(cur)) || ~isempty(parts)
    parts{end+1} = strtrim(cur);
end
if any(cellfun(@isempty, parts))
    error('read_yaml:syntax', '%s line %d: empty item in list.', fname, lineno);
end
end

% ------------------------------------------------------------------------
function v = parse_scalar(str, lineno, fname)
str = strtrim(str);
if numel(str) >= 2 && ((str(1) == '''' && str(end) == '''') || (str(1) == '"' && str(end) == '"'))
    v = str(2:end-1);
elseif any(strcmp(str, {'true', 'True', 'TRUE'}))
    v = true;
elseif any(strcmp(str, {'false', 'False', 'FALSE'}))
    v = false;
elseif any(strcmp(str, {'null', 'Null', 'NULL', '~'}))
    v = [];
elseif ~isempty(regexp(str, '^[-+]?(\d+\.?\d*|\.\d+)([eE][-+]?\d+)?$', 'once'))
    v = str2double(str);
elseif any(strcmpi(str, {'.inf', '+.inf'})), v = Inf;
elseif strcmpi(str, '-.inf'), v = -Inf;
elseif strcmpi(str, '.nan'), v = NaN;
elseif any(str(1) == '&*!|>%@`''"')
    error('read_yaml:unsupported', '%s line %d: unsupported YAML syntax "%s".', fname, lineno, str);
else
    v = str;               % plain string
end
end

% ------------------------------------------------------------------------
function ln = strip_comment(ln)
% Remove "# ..." when the # starts the line or follows whitespace, outside quotes.
q = '';
for i = 1:numel(ln)
    c = ln(i);
    if isempty(q) && (c == '''' || c == '"') && opens_quote(ln, i), q = c;
    elseif c == q, q = '';
    elseif isempty(q) && c == '#' && (i == 1 || ln(i-1) == ' ')
        ln = ln(1:i-1); return
    end
end
end

% ------------------------------------------------------------------------
function tf = opens_quote(str, i)
% A quote starts a quoted string only at the start of a value, not inside a word (Adam's).
j = i - 1;
while j >= 1 && str(j) == ' ', j = j - 1; end
tf = j < 1 || any(str(j) == ':[{,');
end

% ------------------------------------------------------------------------
function key = check_key(key, lineno, fname)
if ~isvarname(key)
    error('read_yaml:key', '%s line %d: key "%s" is not a valid MATLAB name.', fname, lineno, key);
end
end
