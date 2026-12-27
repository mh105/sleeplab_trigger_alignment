function [summary,issue,confirmed] = verify_terminal_drift(before,after,edges,width_sec,reference,witnesses,original,reference_bias)
%VERIFY_TERMINAL_DRIFT Verify a sustained rate change and one optional extra ramp.
% EDGES in segment seconds is [onset, (extra onset, (extra end,)) end].
% Only the inner boundaries of the extra ramp can use a corroborator.
% WITNESSES lists prevalidated pairs and their fixed, pre-delivery bias_sec.
% ORIGINAL optionally fixes the source of each check to its pre-delivery
% assignment. No bias or timing parameter is learned from delivered data.
if nargin<6, witnesses = []; end
delivery = nargin>=7 && ~isempty(original);
if delivery
    % Freeze the pre-delivery reference expectation at both levels. A
    % witness bias is relative to that reference and is applied once.
    reference_bias = original.reference_bias_sec(1);
elseif nargin<8
    reference_bias = 0;
end
assert(isscalar(reference_bias) && isfinite(reference_bias) && abs(reference_bias)<=.025 && ...
    (reference_bias==0 || string(reference)=="ECG"), ...
    'verify_terminal_drift:InvalidBias','Expected a frozen ECG reference bias within 25 ms.')
after.delay_sec = after.delay_sec-reference_bias;
assert(isvector(edges) && ismember(numel(edges),2:4) && ...
    all(isfinite(edges)) && all(diff(edges)>0), ...
    'verify_terminal_drift:InvalidEdges','Expected two to four increasing times.')
reference = string(reference);
[summary,confirmed] = verify_pair(before,after,edges([1 end]),width_sec, ...
    reference,0,true,1);
if numel(edges)>2
    terminal = numel(edges)==3;
    secondary = verify_pair(before,after,edges(2:3),width_sec,reference,0,terminal,2);
    missing = secondary.status=="insufficient evidence";
    if delivery
        planned = original(original.level==2,:);
        assert(isequal(secondary.region,planned.region),'verify_terminal_drift:RegionMismatch', ...
            'Pre-delivery and delivered checks must use the same regions.')
        % A new reference observation cannot replace an original witness.
        missing = missing | planned.source~=reference;
    end
    % Keep the primary interior and terminal coverage mandatory. If either
    % flank lacks support, compare both flanks using a single witness.
    required = secondary.region=="interior" | secondary.region=="tail";
    flanks = [1 height(secondary)];
    if any(missing) && ~any(missing & required) && ~any(startsWith(secondary.status,"residual"))
        replace = missing;
        if ~terminal && any(missing(flanks)), replace(flanks) = true; end
        for j = 1:numel(witnesses)
            pair = string(witnesses(j).pair);
            bias = witnesses(j).bias_sec;
            assert(pair~=reference && isscalar(bias) && isfinite(bias) && abs(bias)<=.015, ...
                'verify_terminal_drift:InvalidWitness','Expected another pair with a fixed bias within 15 ms.')
            if delivery && any(planned.source(replace)~=pair | planned.bias_sec(replace)~=bias)
                continue
            end
            other = verify_pair(before,after,edges(2:3),width_sec,pair,bias,terminal,2);
            if all(other.status(replace)=="verified") && all(other.status(flanks)=="verified") && ...
                    ~any(startsWith(other.status,"residual"))
                secondary(replace,:) = other(replace,:);
                break
            end
        end
    end
    if delivery
        lost = secondary.source~=planned.source & secondary.status=="verified";
        secondary.status(lost) = "insufficient evidence";
    end
    summary = [summary;secondary];
end
confirmed.raw_delay_sec = confirmed.delay_sec+reference_bias;
summary.reference_bias_sec = repmat(reference_bias,height(summary),1);
summary.expected_bias_ms = 1000*(summary.bias_sec+reference_bias);

issue = [];
bad = find(summary.status~="verified",1);
if ~isempty(bad)
    id = "InsufficientEvidence";
    if summary.status(bad)=="residual delay", id = "ResidualDelay"; end
    if summary.status(bad)=="residual change", id = "ResidualChange"; end
    issue = MException(char("verify_terminal_drift:"+id), ...
        'Level %d %s verification of %s failed at %.2f–%.2f s (%s).', ...
        summary.level(bad),summary.region(bad),summary.source(bad), ...
        summary.start_sec(bad),summary.end_sec(bad),summary.status(bad));
    if nargout<2, throw(issue), end
end
end

function [s,confirmed] = verify_pair(before,after,bounds,width,pair,bias,terminal,level)
before = before(before.pair==pair,:);
after = after(after.pair==pair,:);
after.delay_sec = after.delay_sec-bias;
[s,~,confirmed] = verify_drift_zone(before,after,bounds,width,terminal);
s.level = repmat(level,height(s),1);
s.source = repmat(pair,height(s),1);
s.bias_sec = repmat(bias,height(s),1);
if level==1, return, end
% verify_drift_zone reports coverage failures first. Sparse measurements
% contradicting the correction must still veto borrowing another signal.
conflict = s.p95_abs_sec>0.015 | abs(s.median_sec)>0.010;
s.status(conflict) = "residual delay";
if all(s.status([1 end])=="verified") && abs(s.median_sec(end)-s.median_sec(1))>0.005
    s.status([1 end]) = "residual change";
end
end
