function val = get_opt(opts, name, default)
%GET_OPT  Read an optional field from an options struct.
%
%   val = rgssc.nlc.get_opt(opts, name, default) returns opts.(name) when it
%   exists and is non-empty, and DEFAULT otherwise.

    if isstruct(opts) && isfield(opts, name) && ~isempty(opts.(name))
        val = opts.(name);
    else
        val = default;
    end
end
