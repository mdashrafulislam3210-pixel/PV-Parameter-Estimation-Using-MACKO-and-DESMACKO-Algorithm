%% RUN_DOUBLE_BUDGET  DESMACKO on the SDM and DDM with the published and the doubled budget.
clc; clear;

S = pv_settings();
seeds = 1:30;
factors = [1 2];
problemList = 1:2;                   % SDM, DDM

cases = {};
for f = factors
    for p = problemList
        cases{end+1} = struct('algo', 'DESMACKO', 'label', sprintf('DESMACKO budget x%d', f), ...
            'problem', S.problems{p}, 'N', S.N, 'maxFES', f*S.maxFES(p), ...
            'beta1', 17.25, 'beta2', 19.20, 'seeds', seeds, ...
            'bestKnown', S.bestKnown(p), 'relTol', S.relTol); %#ok<SAGROW>
    end
end
run_experiment(cases, 'results_double_budget', 'double_budget');
