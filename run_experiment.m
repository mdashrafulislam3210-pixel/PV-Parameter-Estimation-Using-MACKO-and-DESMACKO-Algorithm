function Results = run_experiment(cases, outDir, baseName)
% RUN_EXPERIMENT  Runs a list of cases, saves each finished case as a .mat file in outDir
%   and writes the CSV tables. Cases already saved in outDir are loaded, not repeated.

if ~exist(outDir, 'dir'), mkdir(outDir); end
Results = cell(1, numel(cases));
for i = 1:numel(cases)
    c = cases{i};
    matFile = fullfile(outDir, sprintf('%s_%s.mat', regexprep(c.label, '[^A-Za-z0-9]+', '_'), c.problem));
    if exist(matFile, 'file')
        S = load(matFile); R = S.R;
        fprintf('Loaded %s\n', matFile);
    else
        R = run_case(c);
        save(matFile, 'R');
    end
    Results{i} = R;
end
write_results(Results, fullfile(outDir, baseName));
end
