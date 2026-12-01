function [bestRMSE, bestX, conv, runTime] = DESMACKO_ablation(fobj, lb, ub, dim, N, maxFES, beta1, beta2, seed, M)
% DESMACKO_ablation  DESMACKO with each modification switched on or off.
%   M is a logical vector [M1 M2 M3 M4]:
%     M1 direct random prediction (off: cubature-point prediction of MACKO)
%     M2 difference vector 0.5*(x_r1 - x_r2) added to the prediction
%     M3 measurement centred on the best solution (off: centred on the prediction)
%     M4 greedy selection
%   M = [1 1 1 1] gives the same result as DESMACKO; M = [0 0 0 0] follows the steps of MACKO.

tmax = floor(maxFES/N);
xmin = lb;
xmax = ub;
lb = ones(1,dim).*lb;
ub = ones(1,dim).*ub;
init_rad = abs(max(xmin,xmax));
CPtArray = ones(1,dim).*[1;-1];
conv = zeros(tmax,1);

tic;
rng(seed);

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

    % prediction
    xkk1 = zeros(N,dim);
    Pxx = zeros(N,dim);
    if ~M(1)
        Skk = sqrt(Pkk);
    end
    for j = 1:N
        if M(2)
            candidates = randperm(N);
            r1 = candidates(1);
            r2 = candidates(2);
            deStep = 0.5.*(xkk(r1,:)-xkk(r2,:));
        else
            deStep = zeros(1,dim);
        end
        if M(1)
            xkk1(j,:) = xkk(j,:)+rand(1,dim).*2.*rad1-rad1+ deStep;
            Pxx(j,:) = Pkk(j,:)+Q(j,:);
        else
            XiPrd = xkk(j,:) + (Skk(j,:).*CPtArray);
            XiiPrd = XiPrd+rand(2,dim).*2.*rad1-rad1;
            xkk1(j,:) = sum(XiiPrd,1)/2;
            zzz = XiiPrd-xkk1(j,:);
            Pxx(j,:) = abs(zzz(1,:).*zzz(2,:))+Q(j,:);
            xkk1(j,:) = xkk1(j,:) + deStep;
        end
    end

    % simulated measurement
    if M(3)
        zk = bestX+sin(rand(N,dim)*2*pi).*abs(xkk1-repmat(bestX,N,1));
    else
        zk = xkk1+sin(rand(N,dim)*2*pi).*abs(xkk1-repmat(bestX,N,1));
    end

    % measurement prediction and gain
    zkk1 = zeros(N,dim);
    Pzz = zeros(N,dim);
    if M(1)
        for j = 1:N
            zkk1(j,:) = xkk1(j,:)+rand(1,dim).*2.*rad2-rad2;
            Pzz(j,:) = abs(Pxx(j,:))+R(j,:);
        end
        Px = sqrt(Pxx);
        Pz = sqrt(Pzz);
        Pxz = abs(Px.*Pz);
        G = Pxz./Pzz;
    else
        Pxz = zeros(N,dim);
        Skk1 = sqrt(Pxx);
        for j = 1:N
            XiEst = xkk1(j,:) + (Skk1(j,:).*CPtArray);
            ZiiEst = XiEst+rand(2,dim).*2.*rad2-rad2;
            zkk1(j,:) = sum(ZiiEst,1)/2;
            zz = ZiiEst-zkk1(j,:);
            Pzz(j,:) = abs(zz(1,:).*zz(2,:))+R(j,:);
            xx = XiEst-xkk1(j,:);
            Pxz(j,:) = abs(xx(1,:).*zz(2,:));
        end
        G = Pxz./Pzz;
    end

    % correction and clipping
    xkk = xkk1+G.*(zk-zkk1);
    Pkk = Pxx-G.*Pzz;
    for j = 1:N
        Flag4ub = xkk(j,:)>ub;
        Flag4lb = xkk(j,:)<lb;
        xkk(j,:) = (xkk(j,:).*(~(Flag4ub | Flag4lb)))+ub.*Flag4ub+lb.*Flag4lb;
    end

    for j = 1:N
        fit(j) = fobj(xkk(j,:));
    end
    fe = fe+N;

    if M(4)
        for j = 1:N
            if fit(j) > oldFit(j)
                xkk(j,:) = xold(j,:);
                Pkk(j,:) = Pold(j,:);
                fit(j) = oldFit(j);
            end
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
