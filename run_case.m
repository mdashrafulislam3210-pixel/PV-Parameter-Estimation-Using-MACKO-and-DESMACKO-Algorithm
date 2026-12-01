function R = run_case(c)
% RUN_CASE  Runs one algorithm setting on one problem for all seeds in c.seeds.
%   c fields: algo ('DESMACKO', 'MACKO' or 'ABLATION'), label, problem, N, maxFES,
%             beta1, beta2, seeds, bestKnown, relTol and, for 'ABLATION', M = [M1 M2 M3 M4].

[lb, ub, dim, fobj] = pv_problem(c.problem);
nr = numel(c.seeds);
tmax = floor(c.maxFES/c.N);

R.finalRMSE = zeros(nr,1);
R.solution  = zeros(nr,dim);
R.time      = zeros(nr,1);
R.conv      = zeros(tmax,nr);

fprintf('\n%s | %s | maxFES = %d | beta1 = %g | beta2 = %g\n', c.label, c.problem, c.maxFES, c.beta1, c.beta2);
for k = 1:nr
    s = c.seeds(k);
    switch c.algo
        case 'DESMACKO'
            [f, x, cv, tt] = DESMACKO(fobj, lb, ub, dim, c.N, c.maxFES, c.beta1, c.beta2, s);
        case 'MACKO'
            [f, x, cv, tt] = MACKO(fobj, lb, ub, dim, c.N, c.maxFES, c.beta1, c.beta2, s);
        case 'ABLATION'
            [f, x, cv, tt] = DESMACKO_ablation(fobj, lb, ub, dim, c.N, c.maxFES, c.beta1, c.beta2, s, c.M);
    end
    R.finalRMSE(k) = f;
    R.solution(k,:) = x;
    R.time(k) = tt;
    R.conv(:,k) = cv(:);
    fprintf('  seed %3d   RMSE = %.10e   time = %.2f s\n', s, f, tt);
end

thr = c.bestKnown*(1 + c.relTol);
R.best   = min(R.finalRMSE);
R.mean   = mean(R.finalRMSE);
R.median = median(R.finalRMSE);
R.worst  = max(R.finalRMSE);
R.std    = std(R.finalRMSE);
R.SR     = 100*mean(R.finalRMSE <= thr);
R.meanTime = mean(R.time);
[~, ib] = min(R.finalRMSE);
R.bestSeed = c.seeds(ib);
R.bestSolution = R.solution(ib,:);
R.Ical = pv_model_current(c.problem, R.bestSolution);
R.FEsToSuccess = nan(nr,1);          % evaluations needed to reach the success level
for k = 1:nr
    it = find(R.conv(:,k) <= thr, 1);
    if ~isempty(it), R.FEsToSuccess(k) = it*c.N; end
end
R.case = c;

fprintf('  best %.10e | mean %.10e | std %.3e | SR %.1f%% | mean time %.2f s\n', ...
    R.best, R.mean, R.std, R.SR, R.meanTime);
end
