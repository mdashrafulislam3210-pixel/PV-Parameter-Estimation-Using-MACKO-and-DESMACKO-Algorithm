%% RUN_MAIN  DESMACKO and MACKO on the five PV problems, 30 runs each (seeds 1-30).
clc; clear;

S = pv_settings();
seeds = 1:30;
algorithms = {                       % label, algorithm, beta1, beta2
    'DESMACKO', 'DESMACKO', 17.25, 19.20
    'MACKO',    'MACKO',    12,    12
    };
problemList = 1:5;                   % 1 SDM, 2 DDM, 3 PWP201, 4 STP6, 5 STM6

cases = {};
for a = 1:size(algorithms,1)
    for p = problemList
        cases{end+1} = struct('algo', algorithms{a,2}, 'label', algorithms{a,1}, ...
            'problem', S.problems{p}, 'N', S.N, 'maxFES', S.maxFES(p), ...
            'beta1', algorithms{a,3}, 'beta2', algorithms{a,4}, 'seeds', seeds, ...
            'bestKnown', S.bestKnown(p), 'relTol', S.relTol); %#ok<SAGROW>
    end
end
run_experiment(cases, 'results_main', 'main');
