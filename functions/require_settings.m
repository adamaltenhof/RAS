function require_settings(opts, names, caller)
%REQUIRE_SETTINGS  Error if required name-value settings were not given.
%
%   Name-value arguments without a default are absent from opts when not passed.
%   Settings such as Alpha, Lambda and Dwell have no sensible default, so a call
%   without them stops here instead of silently using a hidden value.

missing = names(~isfield(opts, names));
if ~isempty(missing)
    error('RAS:missingSetting', ...
        '%s: missing required setting(s): %s. Pass them as name=value, e.g. %s=...', ...
        caller, strjoin(missing, ', '), missing{1});
end
end
