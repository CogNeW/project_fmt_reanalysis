function [in_theta_group, in_comparison_group] = vanengen_groups(cfg, exp_num, participants)
%VANENGEN_GROUPS  van Engen et al.'s (2026) theta-peak group and the comparison group.
%   [in_theta_group, in_comparison_group] = vanengen_groups(cfg, exp_num, participants)
%   in_theta_group: participants in their theta analyses (on their theta-peak
%   list and not rejected by their trial minimum). in_comparison_group:
%   participants not on their list. Participants on the list whom they rejected
%   for low trial counts are in neither group.
exp_cfg = cfg.exp(exp_num);
analysed = setdiff(exp_cfg.vanengen_theta_participants, exp_cfg.vanengen_rejected_low_trials);
in_theta_group = ismember(participants, analysed);
in_comparison_group = ~ismember(participants, exp_cfg.vanengen_theta_participants);
end
