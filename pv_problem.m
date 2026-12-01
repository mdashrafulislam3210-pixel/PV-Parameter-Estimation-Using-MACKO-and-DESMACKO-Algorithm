function [lb, ub, dim, fobj] = pv_problem(name)
% PV_PROBLEM  Search bounds and RMSE objective of a PV parameter estimation problem.
%   name: 'SDM', 'DDM', 'PWP201', 'STP6' or 'STM6'
%   Parameter order:
%     SDM, PWP201, STP6, STM6 : x = [Iph, Isd, Rs, n, Rsh]
%     DDM                     : x = [Iph, Isd1, Isd2, Rs, n1, n2, Rsh]
%   PWP201 uses module-level parameters; STP6 and STM6 use cell-level parameters (Ns = 36).

switch name
    case 'SDM'
        fobj = @sdm;    lb = [0,0,0,1,0];          ub = [1,1e-6,0.5,2,100];
    case 'DDM'
        fobj = @ddm;    lb = [0,0,0,0,1,1,0];      ub = [1,1e-06,1e-06,0.5,2,2,100];
    case 'PWP201'
        fobj = @pwp201; lb = [0,0,0,1,0];          ub = [2,50e-06,2,50,2000];
    case 'STP6'
        fobj = @stp6;   lb = [0,1e-06,0,1,0];      ub = [10,2e-06,10e-03,2,10];
    case 'STM6'
        fobj = @stm6;   lb = [0,0,0,1,0];          ub = [10,2e-06,10e-03,2,20];
    otherwise
        error('Unknown problem %s. Use SDM, DDM, PWP201, STP6 or STM6.', name);
end
dim = numel(lb);
end

function o = sdm(x)
[v, b, T] = pv_data('SDM');
q = 1.602e-19;
k = 1.380649e-23;
for i = 1:26
    RR(i) = b(i)-x(1)+x(2)*(exp(q*(v(i)+x(3)*b(i))/(x(4)*k*T))-1)+(v(i)+x(3)*b(i))/x(5);
end
o = sqrt(1/26*(sum(RR.^2)));
end

function o = ddm(x)
[v, b, T] = pv_data('DDM');
q = 1.602e-19;
k = 1.380649e-23;
for i = 1:26
    RR(i) = b(i)-x(1)+x(2)*(exp(q*(v(i)+x(4)*b(i))/(x(5)*k*T))-1)+x(3)*(exp(q*(v(i)+x(4)*b(i))/(x(6)*k*T))-1)+(v(i)+x(4)*b(i))/x(7);
end
o = sqrt(1/26*(sum(RR.*RR)));
end

function o = pwp201(x)
[v, b, T] = pv_data('PWP201');
q = 1.602e-19;
k = 1.380649e-23;
for i = 1:25
    RR(i) = x(1)-x(2)*(exp(q*(v(i)+x(3)*b(i))/(x(4)*k*T))-1)-(v(i)+x(3)*b(i))/x(5)-b(i);
end
o = sqrt(1/25*(sum(RR.*RR)));
end

function o = stp6(x)
[v, b, T, Ns] = pv_data('STP6');
q = 1.602e-19;
k = 1.380649e-23;
for i = 1:22
    RR(i) = -[x(1)-x(2)*(exp(q*(v(i)+Ns*x(3)*b(i))/(x(4)*Ns*k*T))-1)-(v(i)+x(3)*Ns*b(i))/(x(5)*Ns)-b(i)];
end
o = sqrt(1/22*(sum(RR.*RR)));
end

function o = stm6(x)
[v, b, T, Ns] = pv_data('STM6');
q = 1.602e-19;
k = 1.380649e-23;
for i = 1:18
    RR(i) = -[x(1)-x(2)*(exp(q*(v(i)+Ns*x(3)*b(i))/(x(4)*Ns*k*T))-1)-(v(i)+x(3)*Ns*b(i))/(x(5)*Ns)-b(i)];
end
o = sqrt(1/18*(sum(RR.*RR)));
end
