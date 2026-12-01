function Ical = pv_model_current(name, x)
% PV_MODEL_CURRENT  Model current at each measured voltage for the parameter vector x.
%   The implicit model equation is solved with fzero, started from the measured current.

[v, b, T, Ns] = pv_data(name);
q = 1.602e-19;
k = 1.380649e-23;

switch name
    case {'SDM','PWP201'}
        f = @(I,V) x(1) - x(2)*(exp(q*(V+x(3)*I)/(x(4)*k*T))-1) - (V+x(3)*I)/x(5) - I;
    case 'DDM'
        f = @(I,V) x(1) - x(2)*(exp(q*(V+x(4)*I)/(x(5)*k*T))-1) ...
                        - x(3)*(exp(q*(V+x(4)*I)/(x(6)*k*T))-1) - (V+x(4)*I)/x(7) - I;
    case {'STP6','STM6'}
        f = @(I,V) x(1) - x(2)*(exp(q*(V+Ns*x(3)*I)/(x(4)*Ns*k*T))-1) - (V+x(3)*Ns*I)/(x(5)*Ns) - I;
end

Ical = zeros(size(v));
opts = optimset('TolX',1e-14,'Display','off');
for i = 1:numel(v)
    Ical(i) = fzero(@(I) f(I,v(i)), b(i), opts);
end
end
