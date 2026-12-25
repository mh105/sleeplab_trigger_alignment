function [timing,loss] = terminal_hinge(t,y,stop,onset)
%TERMINAL_HINGE Estimate an onset or refit two continuous rates at a fixed one.
% All inputs use segment-local seconds. This provisional clock is used only
% to find the onset and measure residuals. The common clock is fitted later.
t = t(:);
y = y(:);
origin = mean(t);
X = [ones(size(t)) t-origin];
if nargin<4
    grid = linspace(t(5),t(end-4),41);
    [~,k] = min(arrayfun(@profile,grid));
    onset = fminbnd(@profile,grid(max(k-1,1)),grid(min(k+1,end)));
end
[loss,b] = profile(onset);
timing = struct('offset_sec',b(1)-b(2)*origin,'drift_sec_per_sec',b(2), ...
    'zones',[onset stop b(3)*(stop-onset)]);

    function [cost,coef] = profile(u)
        % Soft L1 regression on window centers, 2 ms transition scale.
        A = [X max(t-u,0)];
        coef = A\y;
        for iter = 1:30
            r = A*coef-y;
            weight = (1+(r/.002).^2).^(-.25);
            next = (A.*weight)\(y.*weight);
            change = max(abs(A*(next-coef)));
            coef = next;
            if change<1e-8, break, end
        end
        cost = sum(hypot(.002,A*coef-y)-.002);
    end
end
