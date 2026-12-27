function [probes,issue] = verify_retained_drift(probes,windows,fit,confirmed)
%VERIFY_RETAINED_DRIFT Bound the error of leaving a small proposal uncorrected.
% Step 4 uses original windows. Step 6 repeats both checks on the same
% windows confirmed by verify_physiology_alignment, including secondary pairs.
% Candidate times are segment-local. Evaluate the fit in recording time.
issue = [];
delivery = nargin>=4;
if ~delivery, confirmed = []; end
original = probes; % Hold out overlapping failures together, independent of loop order.
for k = 1:numel(probes)
    p = probes{k};
    if delivery
        if p.status~="retained", continue, end
    elseif p.status~="review" || ~isfield(p,'allow_retention') || ~p.allow_retention
        continue
    end
    candidates = p.candidate;
    if isfield(p,'contrasts'), candidates = p.contrasts; end
    checks = cell(height(candidates),1);
    for j = 1:height(candidates)
        c = candidates(j,:);
        relative = windows.local_sec-c.center_sec;
        use = windows.segment==c.segment & windows.pair==c.pair & ...
            windows.status=="accepted" & relative>=-480 & relative<480;
        if isfield(p,'clinical_interval_sec')
            use = use & windows.local_sec>=p.clinical_interval_sec(1) & ...
                windows.local_sec<p.clinical_interval_sec(2);
        end
        w = windows(use,:);
        r = w.delay_sec-physiology_delay(fit,w.time_sec);
        if delivery
            a = confirmed(use,:);
            assert(isequal(w.time_sec,a.time_sec) && isequal(w.segment,a.segment) && ...
                isequal(w.pair,a.pair),'verify_retained_drift:WindowMismatch', ...
                'Expected identical segments, pairs and window centers.')
            matched = a.status=="accepted" & sign(a.peak_r)==sign(w.peak_r);
            r = [r a.delay_sec];
        else
            matched = true(height(w),1);
        end
        bias = zeros(height(w),1);
        secondary = c.pair=="ECG" && isfield(fit,'secondary_ecg');
        if c.pair=="ECG" && ~secondary, bias = expected_ecg_bias(fit,w); end
        [q,peak_only] = check_contrast(c,w,relative(use),r,matched,bias);
        q.peak_only = peak_only;
        q.position = false;
        q.gap = [];
        q.secondary = [];
        prior = [];
        if delivery && isfield(p.retention,'secondary'), prior = p.retention(j).secondary; end
        used = delivery && isfield(p.retention,'position') && p.retention(j).position;
        if peak_only && (~delivery || (~isempty(prior) && ~used))
            if delivery
                [q.secondary,reason] = check_secondary_drift(original,k,c,windows,fit,w,r, ...
                    confirmed,matched,prior);
            else
                [q.secondary,reason] = check_secondary_drift(original,k,c,windows,fit,w,r);
            end
            if ~isempty(q.secondary)
                q.status = "within tolerance";
            elseif reason~=""
                q.status = reason;
            end
        elseif ~isempty(prior) && (q.status=="within tolerance" || q.status=="check gap")
            q.status = "Original disputed windows no longer confirmed";
        end
        % Try position only for an otherwise unresolved ECG peak. Never
        % grant a new exception on delivery, or replace a lost witness.
        if secondary && peak_only && q.status~="within tolerance" && (~delivery || used)
            bias = expected_ecg_bias(fit,w);
            [q.secondary,reason] = check_secondary_drift(original,k,c,windows,fit,w,r, ...
                confirmed,matched,prior,bias);
            if ~isempty(q.secondary)
                q.position = true;
                q.max_abs_sec = q.secondary.max_abs_sec;
                q.status = "within tolerance";
            elseif reason~=""
                q.status = reason;
            end
        end
        previous = [];
        if delivery, previous = p.retention(j).gap; end
        if q.status=="check gap"
            [q.gap,q.status] = check_drift_gap(p,w(matched,:),fit,delivery,previous);
        elseif ~isempty(previous) && q.status=="within tolerance"
            % Losing an endpoint can hide a previous gap at the edge.
            q.status = "Original gap endpoints no longer confirmed";
        end
        checks{j} = q;
        fprintf(['  %s, segment %d at %.2f min, no extra slope. Matched %d/%d ' ...
            '(%d/%d/%d), max gap %.1f s, peak residual %.2f ms, ' ...
            'max flank difference %.2f ms. %s\n'],c.pair,c.segment,c.center_sec/60, ...
            sum(q.count),q.tested,q.count,q.max_gap_sec,1000*max(q.max_abs_sec), ...
            1000*max(abs(q.flank_sec)),q.status)
        if any(bias)
            fprintf('    Raw ECG peak %.2f ms. Position predictions apply only to the peak check.\n', ...
                1000*max(q.raw_max_abs_sec))
        end
        if ~isempty(q.gap)
            g = q.gap;
            fprintf(['    WARNING: Short windows for coverage only, %.1f to %.1f s. ' ...
                '%d/%d usable, %d independent centers selected, max spacing %.1f s.\n'], ...
                g.anchors_sec,nnz(g.windows.usable),height(g.windows), ...
                nnz(g.windows.selected),g.max_spacing_sec)
        end
        if ~isempty(q.secondary) && ~q.position
            a = q.secondary;
            fprintf(['    WARNING: %s exceeds the common clock residual limit. ' ...
                'Withholding %.2f to %.2f min gives a %.2f ms peak against its own fit. ' ...
                'Common clock confirmed by %s.\n'],c.pair,a.interval_sec/60, ...
                1000*a.max_abs_sec(end),strjoin(a.witnesses,', '))
            if a.m2_warning
                fprintf(['    WARNING: Isolated EOG_M2 excursion, suspected M2 noise. ' ...
                    'Mastoid, bipolar EOG and ECG agree at all %d disputed centers. ' ...
                    'Retaining the common clock.\n'],height(a.peak_support_sec))
            end
        end
        if q.status~="within tolerance" && isempty(issue)
            issue = MException('fit_physiology_alignment:UnresolvedChange', ...
                'Segment %d, %s near %.1f s requires review. %s.', ...
                c.segment,c.pair,c.center_sec,q.status);
        end
    end
    failed = find(cellfun(@(q) q.status~="within tolerance",checks),1);
    if ~isempty(failed)
        probes{k}.status = "review";
        probes{k}.reason = checks{failed}.status;
    end
    if delivery
        probes{k}.retention_delivery = [checks{:}];
    else
        probes{k}.retention = [checks{:}];
        if isempty(failed)
            probes{k}.status = "retained";
            fprintf('  WARNING: Zone %d retains the common clock pending delivery checks. %s.\n', ...
                k,p.reason)
        end
    end
end
end

function [q,peak_only] = check_contrast(c,w,t,r,matched,bias)
peak_only = false;
q.tested = numel(t);
q.pair = c.pair;
q.center_sec = c.center_sec;
q.contrast_sec = c.contrast_sec;
t = t(matched);
r = r(matched,:);
left = t< -180;
right = t>=180;
q.count = [nnz(left) nnz(~left & ~right) nnz(right)];
gaps = diff(w.local_sec(matched));
q.max_gap_sec = max([0;gaps]);
q.max_abs_sec = nan(1,size(r,2));
q.raw_max_abs_sec = q.max_abs_sec;
q.flank_sec = q.max_abs_sec;
if ~isempty(t)
    q.raw_max_abs_sec = max(abs(r),[],1);
    q.max_abs_sec = max(abs(r-bias(matched)),[],1);
end
% Never subtract a position change from the observed flank contrast.
if any(left) && any(right)
    q.flank_sec = median(r(right,:),1)-median(r(left,:),1);
end
if ~isfinite(c.contrast_sec) || abs(c.contrast_sec)>0.015
    q.status = "Original contrast exceeds 15 ms";
elseif any(q.count<3) || numel(t)<0.8*q.tested || any(diff(t)<=0)
    q.status = "Insufficient matched windows around the proposed change";
elseif any(~isfinite(r),'all') || any(q.max_abs_sec>0.015) || any(abs(q.flank_sec)>0.015)
    q.status = "Residual delay or flank change exceeds 15 ms";
    peak_only = all(isfinite(r),'all') && all(abs(q.flank_sec)<=0.015) && ...
        any(q.max_abs_sec>0.015) && q.max_gap_sec<=180;
elseif nnz(gaps>180)>1 || q.max_gap_sec>240
    q.status = compose("Multiple gaps over 180 s or gap too large (maximum %.1f s)",q.max_gap_sec);
elseif q.max_gap_sec>180
    q.status = "check gap";
else
    q.status = "within tolerance";
end
end
