function write_results(Results, baseName)
% WRITE_RESULTS  Writes <baseName>_summary.csv (one row per case) and
%                <baseName>_runs.csv (one row per run) from a cell array of run_case outputs.

fid = fopen([baseName '_summary.csv'], 'w');
fprintf(fid, 'Case,Problem,beta1,beta2,N,maxFES,FirstSeed,LastSeed,Best,Mean,Median,Worst,Std,SR_percent,MeanTime_s,BestSeed\n');
for i = 1:numel(Results)
    R = Results{i}; c = R.case;
    fprintf(fid, '"%s","%s",%g,%g,%d,%d,%d,%d,%.10e,%.10e,%.10e,%.10e,%.10e,%.2f,%.4f,%d\n', ...
        c.label, c.problem, c.beta1, c.beta2, c.N, c.maxFES, c.seeds(1), c.seeds(end), ...
        R.best, R.mean, R.median, R.worst, R.std, R.SR, R.meanTime, R.bestSeed);
end
fclose(fid);

fid = fopen([baseName '_runs.csv'], 'w');
fprintf(fid, 'Case,Problem,Seed,FinalRMSE,Time_s,FEsToSuccess,x1,x2,x3,x4,x5,x6,x7\n');
for i = 1:numel(Results)
    R = Results{i}; c = R.case;
    for k = 1:numel(c.seeds)
        x = nan(1,7); x(1:size(R.solution,2)) = R.solution(k,:);
        fprintf(fid, '"%s","%s",%d,%.10e,%.4f,%g', c.label, c.problem, c.seeds(k), ...
            R.finalRMSE(k), R.time(k), R.FEsToSuccess(k));
        fprintf(fid, ',%.10e', x);
        fprintf(fid, '\n');
    end
end
fclose(fid);
fprintf('Results written to %s_summary.csv and %s_runs.csv\n', baseName, baseName);
end
