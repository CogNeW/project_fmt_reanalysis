function result = add_labels(result, varargin)
%ADD_LABELS  Put name/value label columns at the front of a results table.
%   result = add_labels(result, 'experiment', 1, 'test', "two-stage")
assert(mod(numel(varargin), 2) == 0, 'Labels must come in name/value pairs.');
for k = numel(varargin) - 1:-2:1
    value = varargin{k + 1};
    if ischar(value)
        value = string(value);
    end
    result = addvars(result, repmat(value, height(result), 1), ...
                     'Before', 1, 'NewVariableNames', varargin{k});
end
end
