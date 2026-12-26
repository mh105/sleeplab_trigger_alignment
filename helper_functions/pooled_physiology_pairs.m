function pairs = pooled_physiology_pairs(fit)
% Only missing coverage can be supplemented. Never reinstate a failed fit.
names = fit.pair_names(:);
pairs = names(fit.pair_status(:)=="insufficient coverage" & names~=fit.reference).';
end
