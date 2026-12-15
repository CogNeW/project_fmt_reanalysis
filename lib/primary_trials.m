function [trials, set_size_term] = primary_trials(trials, exp_num)
%PRIMARY_TRIALS  Restrict to the trials of the primary test, and give its set-size term.
%   Exp 1: set sizes 3 and 6, with a set-size factor. Set size 1 is at
%   ceiling, and memory load drives both theta and accuracy.
%   Exp 2: every trial is set size 6, so no set-size term.
if exp_num == 1
    trials = trials(ismember(trials.set_size, [3 6]), :);
    set_size_term = 'factor';
else
    set_size_term = 'none';
end
end
