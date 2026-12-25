function [pairs, priority] = physiology_pairs()
%PHYSIOLOGY_PAIRS Stable row order in diagnostics and order of preference.
% Preserve the original three row indices in saved model arrays.
pairs = ["EOG_M2","EOG_bipolar","ECG","Mastoid"];
priority = [4 1 3 2];
end
