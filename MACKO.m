function [bestRMSE, bestX, conv, runTime] = MACKO(fobj, lb, ub, dim, N, maxFES, beta1, beta2, seed)
% MACKO  One run of the multi-agent cubature Kalman optimizer.
%   [bestRMSE, bestX, conv, runTime] = MACKO(fobj, lb, ub, dim, N, maxFES, beta1, beta2, seed)
%   beta1 and beta2 are the radius coefficients of the prediction and estimation steps.
%   conv(t) is the best-so-far objective value after t*N function evaluations.

rng(seed);
tic;
T = floor(maxFES/N);
xmin = lb;
xmax = ub;

bestX = zeros(1,dim);
AllFitness = inf*ones(N,1);
conv = zeros(1,T);
it = 1;
lb = ones(1,dim).*lb;
ub = ones(1,dim).*ub;

CPtArray = ones(1,dim).*[1;-1];
init_rad = abs(max(xmin,xmax));

if size(ub,2) > 1
    for i = 1:dim
        xkk(:,i) = rand(N,1).*(ub(i)-lb(i))+lb(i);
    end
end
Pkk = abs(0.5+0.123.*randn(N,dim));
bestRMSE = inf;

while it <= T
    Q = abs(0.5+0.123.*randn(N,dim));
    R = abs(0.5+0.123.*randn(N,dim));

    for i = 1:N
        Flag4ub = xkk(i,:)>ub;
        Flag4lb = xkk(i,:)<lb;
        xkk(i,:) = (xkk(i,:).*(~(Flag4ub+Flag4lb)))+ub.*Flag4ub+lb.*Flag4lb;
    end

    for i = 1:N
        AllFitness(i) = fobj(xkk(i,:));
    end
    [sortedFit,sortIdx] = sort(AllFitness);
    if sortedFit(1) < bestRMSE
        bestX = xkk(sortIdx(1),:);
        bestRMSE = sortedFit(1);
    end

    % prediction with two cubature points per dimension
    Skk = sqrt(Pkk);
    for t2 = 1:N
        XiPrd = xkk(t2,:) + (Skk(t2,:).*CPtArray);
        radiusPrd = exp(-beta1*it/T)*init_rad;
        XiiPrd = XiPrd+rand(2,dim).*2.*radiusPrd-radiusPrd;
        xkk1(t2,:) = sum(XiiPrd,1)/2;
        zzz = XiiPrd-xkk1(t2,:);
        Pkk1(t2,:) = abs(zzz(1,:).*zzz(2,:))+Q(t2,:);
    end

    % simulated measurement
    zk = xkk1+(sin(rand(N,dim)*2*pi)).*abs(xkk1-repmat(bestX,N,1));

    % measurement prediction
    Skk1 = sqrt(Pkk1);
    for t3 = 1:N
        XiEst = xkk1(t3,:) + (Skk1(t3,:).*CPtArray);
        radiusEst = exp(-beta2*it/T)*init_rad;
        ZiiEst = XiEst+rand(2,dim).*2.*radiusEst-radiusEst;
        zkk1(t3,:) = sum(ZiiEst,1)/2;
        zz = ZiiEst-zkk1(t3,:);
        Pzz(t3,:) = abs(zz(1,:).*zz(2,:))+R(t3,:);
        xx = XiEst-xkk1(t3,:);
        Pxz(t3,:) = abs(xx(1,:).*zz(2,:));
    end
    G = Pxz./Pzz;

    % correction
    xkk = xkk1 + G.*(zk - zkk1);
    Pkk = Pkk1 - G.*Pzz;

    conv(it) = bestRMSE;
    it = it+1;
end
runTime = toc;
end
