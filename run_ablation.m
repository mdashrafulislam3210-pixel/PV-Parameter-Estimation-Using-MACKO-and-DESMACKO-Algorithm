%% RUN_ABLATION  Contribution of the four modifications M1-M4 of DESMACKO (seeds 1-30).
%  M1 direct random prediction, M2 difference vector, M3 best-centred measurement, M4 greedy selection.
clc; clear;

S = pv_settings();
seeds = 1:30;
variants = {                          % label, [M1 M2 M3 M4]
    'MACKO steps (none)',  [0 0 0 0]
    'MACKO + M1',          [1 0 0 0]
    'MACKO + M2',          [0 1 0 0]
    'MACKO + M3',          [0 0 1 0]
    'MACKO + M4',          [0 0 0 1]
    'DESMACKO without M1', [0 1 1 1]
    'DESMACKO without M2', [1 0 1 1]
    'DESMACKO without M3', [1 1 0 1]
    'DESMACKO without M4', [1 1 1 0]
    'DESMACKO',            [1 1 1 1]
    };
problemList = 1:5;

cases = {};
for v = 1:size(variants,1)
    for p = problemList
        cases{end+1} = struct('algo', 'ABLATION', 'label', variants{v,1}, 'M', logical(variants{v,2}), ...
            'problem', S.problems{p}, 'N', S.N, 'maxFES', S.maxFES(p), ...
            'beta1', 17.25, 'beta2', 19.20, 'seeds', seeds, ...
            'bestKnown', S.bestKnown(p), 'relTol', S.relTol); %#ok<SAGROW>
    end
end
run_experiment(cases, 'results_ablation', 'ablation');
