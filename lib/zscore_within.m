function z = zscore_within(values, groups)
%ZSCORE_WITHIN  z-score values separately within each group (e.g. each participant).
z = nan(size(values));
for group = unique(groups)'
    in_group = groups == group;
    z(in_group) = zscore(values(in_group));
end
end
