function [delivery,confirmed,failure] = verify_physiology_alignment( ...
    before, after, timing, duration_sec, segment_i, usable_sec)
%VERIFY_PHYSIOLOGY_ALIGNMENT Check delivered samples on the fitted EDF clock.
% Pair the same windows with the same peak polarity. Edge guards have
% already been applied within each segment. No additional model is fitted.
% Pass [] as segment_i for pooled verification. Request three outputs to
% save diagnostic evidence before throwing a failed accuracy check.

if nargin < 6
    usable_sec = [0 duration_sec];
end
assert(isnumeric(usable_sec) && isreal(usable_sec) && isequal(size(usable_sec),[1 2]) && ...
    0 <= usable_sec(1) && usable_sec(1) < usable_sec(2) && usable_sec(2) <= duration_sec, ...
    'verify_physiology_alignment:InvalidRange', ...
    'Verification requires increasing usable limits within the duration.')
usable_sec = double(usable_sec);
assert(~isfield(timing,'usable_sec') || isequal(timing.usable_sec,usable_sec), ...
    'verify_physiology_alignment:RangeMismatch', ...
    'Verify the same interval used for fitting.')
assert(isequal(before.pair,after.pair) && isequal(before.time_sec,after.time_sec) && ...
    isequal(ismember('segment',before.Properties.VariableNames),ismember('segment',after.Properties.VariableNames)) && ...
    (~ismember('segment',before.Properties.VariableNames) || isequal(before.segment,after.segment)), ...
    'verify_physiology_alignment:WindowMismatch', ...
    'Original and delivered measurements must use the same segments and windows.')
assert(all(before.time_sec >= usable_sec(1) & before.time_sec <= usable_sec(2)), ...
    'verify_physiology_alignment:WindowOutsideRange', ...
    'Verification includes a window outside the usable interval.')

label = 'Recording';
if ~isempty(segment_i)
    label = sprintf('Segment %d',segment_i);
end
failure = [];
reference = timing.reference;
confirmed = after;
matching = before.status == "accepted" & sign(before.peak_r) == sign(after.peak_r);
confirmed.status(after.status == "accepted" & ~matching) = "unconfirmed";
candidates = before.pair == reference & before.status == "accepted" & after.status ~= "edge";
matched = candidates & confirmed.status == "accepted";
t = after.time_sec(matched)-usable_sec(1);
usable_duration = diff(usable_sec);
n = nnz(matched);
residual = after.delay_sec(matched);
p95 = NaN;
if n > 0
    errors = sort(abs(residual));
    p95 = errors(ceil(0.95*n));
end
delivery = struct('reference',reference,'tested',nnz(candidates),'matched',n, ...
    'median_sec',median(residual),'p95_abs_sec',p95);
fprintf(['  %s delivered %s: %d/%d interior measurements confirmed. Median ' ...
    'delay %+.2f ms, absolute p95 %.2f ms.\n'],label,reference,n,nnz(candidates), ...
    1000*delivery.median_sec,1000*p95)
if n < max(10,0.8*nnz(candidates)) || min(t) > usable_duration*0.2 || ...
        max(t) < usable_duration*0.8
    failure = MException('verify_physiology_alignment:InsufficientEvidence', ...
        ['%s failed the %s check after resampling. %d/%d interior measurements ' ...
         'confirmed. Require 80%%, at least 10 windows and coverage near both ends.'], ...
        label,reference,n,nnz(candidates));
elseif ~isfinite(p95) || p95 > 0.015
    failure = MException('verify_physiology_alignment:ResidualDelay', ...
        '%s delivered %s absolute p95 exceeds 15 ms.',label,reference);
end
if ~isempty(failure) && nargout < 3
    throw(failure)
end
end
