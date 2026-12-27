function [profiles,cuts] = physiology_model_profiles(fit,model)
%PHYSIOLOGY_MODEL_PROFILES Compare intercept, accumulated drift and steps.
% All models share the same ramps. Check every knot and both sides of
% each restart on the same grid for decisions and diagnostic comparisons.
knots = physiology_knots(fit,fit.usable_sec);
cuts = zeros(1,0);
if isfield(fit,'restarts') && ~isempty(fit.restarts)
    cuts = fit.restarts.gap_end_sec';
    knots = unique([knots(:);fit.restarts.gap_start_sec;cuts(:)]);
end
profiles = model*[ones(numel(knots),1) (knots(:)-fit.usable_sec(1))/diff(fit.usable_sec) ...
    double(knots(:)>=cuts)]';
end
