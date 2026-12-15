function differences = good_minus_poor(trials, measure, exp_num)
%GOOD_MINUS_POOR  Adam et al.'s binned comparison: mean measure on good minus poor trials.
%   differences = good_minus_poor(trials, measure, exp_num)
%   Exp 1: within set sizes 3 and 6 separately, poor = below the participant's
%          median items correct, good = at or above it; at least 20 trials
%          in each bin. The two set-size differences are averaged.
%   Exp 2: poor = 0-2 items correct, good = 4-6; at least 40 trials in each bin.
%   Positive = more theta on good trials (Adam et al.'s direction), the same
%   sign convention as the two-stage slopes.
%   differences : table with participant, difference
EXP1_MIN_PER_BIN = 20;
EXP2_MIN_PER_BIN = 40;

participants = unique(trials.participant);
difference = nan(numel(participants), 1);
for i = 1:numel(participants)
    own = trials(trials.participant == participants(i) & ~isnan(trials.(measure)), :);
    if exp_num == 2
        is_poor = own.items_correct <= 2;
        is_good = own.items_correct >= 4;
        if nnz(is_poor) >= EXP2_MIN_PER_BIN && nnz(is_good) >= EXP2_MIN_PER_BIN
            difference(i) = mean(own.(measure)(is_good)) - mean(own.(measure)(is_poor));
        end
        continue
    end

    per_set_size = [];
    for set_size = [3 6]
        at_size = own(own.set_size == set_size, :);
        is_poor = at_size.items_correct < median(at_size.items_correct);
        if nnz(is_poor) >= EXP1_MIN_PER_BIN && nnz(~is_poor) >= EXP1_MIN_PER_BIN
            per_set_size(end+1) = mean(at_size.(measure)(~is_poor)) - mean(at_size.(measure)(is_poor)); %#ok<AGROW>
        end
    end
    if ~isempty(per_set_size)
        difference(i) = mean(per_set_size);
    end
end

has_value = ~isnan(difference);
differences = table(participants(has_value), difference(has_value), ...
                    'VariableNames', {'participant', 'difference'});
end
