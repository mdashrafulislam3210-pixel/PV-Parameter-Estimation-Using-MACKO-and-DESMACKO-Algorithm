%% RUN_TUNING  Two-stage grid search for beta1 and beta2 on the SDM.
%  Coarse stage: beta1, beta2 = 8:0.5:20 (625 pairs).
%  Fine stage:   step 0.01 over a 21 x 21 grid around the selected coarse pair (441 pairs).
%  Each pair is run with seeds 1-30; the pair with the lowest best RMSE is selected.
%  Full search: 1066 pairs x 30 runs x 40,000 evaluations = 1.28e9 function evaluations.
clc; clear;

algo     = 'DESMACKO';           % 'DESMACKO' or 'MACKO'
coarse   = 8:0.5:20;
fineStep = 0.01;
fineHalf = 0.10;                 % fine grid: centre +/- fineHalf
fineCentre = [];                 % [beta1 beta2]; empty = best pair of the coarse stage
seeds    = 1:30;

S = pv_settings();
p = 1;                           % SDM
[lb, ub, dim, fobj] = pv_problem(S.problems{p});
outDir = 'results_tuning';
if ~exist(outDir, 'dir'), mkdir(outDir); end

stages = {'coarse', 'fine'};
for s = 1:2
    if s == 1
        [B1, B2] = meshgrid(coarse, coarse);
    else
        if isempty(fineCentre), fineCentre = selected; end
        g1 = round((fineCentre(1)-fineHalf:fineStep:fineCentre(1)+fineHalf)*100)/100;
        g2 = round((fineCentre(2)-fineHalf:fineStep:fineCentre(2)+fineHalf)*100)/100;
        [B1, B2] = meshgrid(g1, g2);
    end
    pairs = [B1(:) B2(:)];
    np = size(pairs,1);
    res = zeros(np, 6);           % beta1 beta2 best mean std SR
    fprintf('\n%s stage, %s: %d pairs\n', stages{s}, algo, np);
    for i = 1:np
        f = zeros(numel(seeds),1);
        for k = 1:numel(seeds)
            if strcmp(algo, 'DESMACKO')
                f(k) = DESMACKO(fobj, lb, ub, dim, S.N, S.maxFES(p), pairs(i,1), pairs(i,2), seeds(k));
            else
                f(k) = MACKO(fobj, lb, ub, dim, S.N, S.maxFES(p), pairs(i,1), pairs(i,2), seeds(k));
            end
        end
        res(i,:) = [pairs(i,:) min(f) mean(f) std(f) 100*mean(f <= S.bestKnown(p)*(1+S.relTol))];
        fprintf('  %4d/%d  beta1 = %5.2f  beta2 = %5.2f  best = %.6e  mean = %.6e\n', i, np, res(i,1:4));
    end
    [~, ib] = min(res(:,3));
    selected = res(ib,1:2);
    fprintf('Selected pair (%s stage): beta1 = %.2f, beta2 = %.2f\n', stages{s}, selected);

    fid = fopen(fullfile(outDir, sprintf('%s_%s.csv', algo, stages{s})), 'w');
    fprintf(fid, 'beta1,beta2,Best,Mean,Std,SR_percent\n');
    fprintf(fid, '%.2f,%.2f,%.10e,%.10e,%.10e,%.2f\n', res');
    fclose(fid);
end
