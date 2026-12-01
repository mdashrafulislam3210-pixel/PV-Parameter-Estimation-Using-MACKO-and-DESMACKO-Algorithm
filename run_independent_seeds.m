%% RUN_INDEPENDENT_SEEDS  Final comparison with seeds 31-60, which were not used to select beta1 and beta2.
clc; clear;

S = pv_settings();
seeds = 31:60;
algorithms = {                                    % label, algorithm, beta1, beta2
    'DESMACKO (17.25, 19.20)', 'DESMACKO', 17.25, 19.20
    'MACKO (12, 12)',          'MACKO',    12,    12
    'MACKO tuned (18.5, 19)',  'MACKO',    18.5,  19
    };
problemList = 1:5;

cases = {};
for a = 1:size(algorithms,1)
    for p = problemList
        cases{end+1} = struct('algo', algorithms{a,2}, 'label', algorithms{a,1}, ...
            'problem', S.problems{p}, 'N', S.N, 'maxFES', S.maxFES(p), ...
            'beta1', algorithms{a,3}, 'beta2', algorithms{a,4}, 'seeds', seeds, ...
            'bestKnown', S.bestKnown(p), 'relTol', S.relTol); %#ok<SAGROW>
    end
end
run_experiment(cases, 'results_independent_seeds', 'independent_seeds');
