function [bestRMSE, bestX, conv, runTime] = DESMACKO(fobj, lb, ub, dim, N, maxFES, beta1, beta2, seed)
% DESMACKO  One run of the DE-guided simplified multi-agent cubature Kalman optimizer.
%   [bestRMSE, bestX, conv, runTime] = DESMACKO(fobj, lb, ub, dim, N, maxFES, beta1, beta2, seed)
%   conv(t) is the best-so-far objective value after t*N function evaluations.

tmax = floor(maxFES/N);
xmin = lb;
xmax = ub;
lb = ones(1,dim).*lb;
ub = ones(1,dim).*ub;
init_rad = abs(max(xmin,xmax));
conv = zeros(tmax,1);

tic;
rng(seed);

% initialization
xkk = zeros(N,dim);
for j = 1:dim
    xkk(:,j) = rand(N,1).*(ub(j)-lb(j))+lb(j);
end
Pkk = abs(0.5+0.123.*randn(N,dim));

fit = zeros(N,1);
for j = 1:N
    fit(j) = fobj(xkk(j,:));
end
[bestRMSE,minIdx] = min(fit);
bestX = xkk(minIdx,:);
conv(1) = bestRMSE;
fe = N;

for t = 1:tmax-1
    rad1 = exp(-beta1*t/tmax)*init_rad;
    rad2 = exp(-beta2*t/tmax)*init_rad;
    Q = abs(0.5+0.123.*randn(N,dim));
    R = abs(0.5+0.123.*randn(N,dim));

    xold = xkk;
    oldFit = fit;
    Pold = Pkk;

    % prediction: random move inside rad1 plus difference vector (M1, M2)
    xkk1 = zeros(N,dim);
    Pxx = zeros(N,dim);
    for j = 1:N
        candidates = randperm(N);
        r1 = candidates(1);
        r2 = candidates(2);
        xkk1(j,:) = xkk(j,:)+rand(1,dim).*2.*rad1-rad1+ 0.5.*(xkk(r1,:)-xkk(r2,:));
        Pxx(j,:) = Pkk(j,:)+Q(j,:);
    end

    % simulated measurement centred on the best solution (M3)
    zk = bestX+sin(rand(N,dim)*2*pi).*abs(xkk1-repmat(bestX,N,1));

    % measurement prediction and gain
    zkk1 = zeros(N,dim);
    Pzz = zeros(N,dim);
    for j = 1:N
        zkk1(j,:) = xkk1(j,:)+rand(1,dim).*2.*rad2-rad2;
        Pzz(j,:) = abs(Pxx(j,:))+R(j,:);
    end
    Px = sqrt(Pxx);
    Pz = sqrt(Pzz);
    Pxz = abs(Px.*Pz);
    G = Pxz./Pzz;

    % correction
    xkk = xkk1+G.*(zk-zkk1);
    Pkk = Pxx-G.*Pzz;

    % clip to the bounds
    for j = 1:N
        Flag4ub = xkk(j,:)>ub;
        Flag4lb = xkk(j,:)<lb;
        xkk(j,:) = (xkk(j,:).*(~(Flag4ub | Flag4lb)))+ub.*Flag4ub+lb.*Flag4lb;
    end

    for j = 1:N
        fit(j) = fobj(xkk(j,:));
    end
    fe = fe+N;

    % greedy selection (M4)
    for j = 1:N
        if fit(j) > oldFit(j)
            xkk(j,:) = xold(j,:);
            Pkk(j,:) = Pold(j,:);
            fit(j) = oldFit(j);
        end
    end

    [val,minIdx] = min(fit);
    if val < bestRMSE
        bestRMSE = val;
        bestX = xkk(minIdx,:);
    end
    conv(t+1) = bestRMSE;
end
runTime = toc;

if fe ~= maxFES
    error('Function evaluations used (%d) differ from maxFES (%d); maxFES must be a multiple of N.', fe, maxFES);
end
end
