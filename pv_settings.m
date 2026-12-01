function S = pv_settings()
% PV_SETTINGS  Problems, evaluation budgets and best-known RMSE values used in the study.

S.problems  = {'SDM','DDM','PWP201','STP6','STM6'};
S.maxFES    = [40000 1050000 750000 750000 750000];
S.bestKnown = [9.8602e-4 9.8248e-4 2.4250e-3 1.5865799e-2 1.79436328e-3];
S.relTol    = 1e-4;     % a run is successful if RMSE <= bestKnown*(1+relTol)
S.N         = 200;      % number of agents
end
