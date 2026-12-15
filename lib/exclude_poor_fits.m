function keep = exclude_poor_fits(trials, r_squared, exp_num, max_sd)
%EXCLUDE_POOR_FITS  van Engen et al.'s (2026) fit-quality exclusion.
%   keep = exclude_poor_fits(trials, r_squared, exp_num, max_sd)
%   True for trials whose specparam R^2 is NOT more than max_sd SDs below the
%   mean of their participant x condition. As in van Engen et al.: the cut is
%   one-sided (only poor fits are removed), and the mean and SD are computed
%   per condition for each participant. Conditions are set size in Exp 1 and
%   performance in Exp 2 (poor 0-2, good 4-6 items correct; trials with 3
%   correct, which van Engen et al. did not analyse, form their own group).
%   Failed fits (R^2 = NaN) are dropped. Apply after selecting the analysed
%   trials, so each mean and SD come from those trials only.
%
%   r_squared : R^2 per trial (one column of trials, passed separately so the
%               delay and cue-baseline fits can each be used)
if exp_num == 1
    condition = trials.set_size;
else
    condition = discretize(trials.items_correct, [0 3 4 7], 'IncludedEdge', 'left');   % 0-2, 3, 4-6
end
groups = findgroups(trials.participant, condition);
keep = false(size(r_squared));
for group = unique(groups)'
    own = groups == group;
    r2 = r_squared(own);
    keep(own) = r2 >= mean(r2, 'omitnan') - max_sd * std(r2, 'omitnan');
end
end
