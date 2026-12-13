function U=powder_jackknife(out,opts)
P=out.scorePoints;a=out.fit.bestAssignment;
id=a.keep(:)&isfinite(a.qAssigned(:))&isfinite(P.w(:))&P.w(:)>0;
xyz=[P.x(id) P.y(id) P.z(id)];w=P.w(id);qref=a.qAssigned(id);tile=P.tile(id);
p=double(out.params(:).');lb=out.coarse.lb(:).';ub=out.coarse.ub(:).';
assert(numel(p)==5&&all(isfinite(p))&&all(ub>lb),'Invalid parameter vector or bounds.');
groups=unique(tile);G=numel(groups);span=ub-lb;
U=struct('method','delete-one-tile jackknife, fixed ring assignments', ...
    'sigma',nan(1,5),'covariance',nan(5),'correlation',nan(5), ...
    'groups',groups,'nGroups',G,'leaveOneOutParams',nan(G,5), ...
    'exitflag',nan(G,1),'hitBound',false(G,1),'messages',{{}},'reliable',false);
U.assumptions='Independent tile blocks; fixed energy, lattice, selected pixels, ring labels and fitted basin. Common-mode biases and cross-tile correlations excluded.';
opt=out.cfg.opt;opt.maxIter=max(opt.maxIter,1000);opt.maxFunEvals=max(opt.maxFunEvals,5000);
qscale=4*pi*out.cfg.beam.EkeV/12.398419843320026;rs=out.cfg.opt.robustScaleQ_Ainv;
% Refit all selected/assigned pixels once, so deletion fits share one objective.
rf=@(pp)local_residual(pp,xyz,w,qref,qscale,rs,out.cfg);
[pFull,~,infFull]=local_bounded_least_squares(rf,p,lb,ub,opt);
U.fullLocalRefit=pFull;U.fullRefitDelta=pFull-p;U.fullExitflag=infFull.exitflag;
U.fullRefitStepFraction=max(abs((pFull-p)./span));
% Check local identifiability in normalized parameter coordinates.
J=zeros(size(xyz,1),5);
for j=1:5
    h=max(1e-6,span(j)*1e-5);pp=pFull;pm=pFull;pp(j)=pp(j)+h;pm(j)=pm(j)-h;
    J(:,j)=(local_q(pp,xyz,qscale)-local_q(pm,xyz,qscale))/(2*h)*span(j);
end
sing=svd(J.*sqrt(w(:)/sum(w)),'econ');
U.normalizedJacobianSingularValues=sing;
U.localRank=nnz(sing>max(sing)*1e-10);
if U.localRank<5,U.messages{end+1}='local pose Jacobian is rank deficient';end
if infFull.exitflag<=0,U.messages{end+1}='all-pixel local refit did not converge';end
if U.fullRefitStepFraction>opts.maxFullRefitStepFraction,U.messages{end+1}='all-pixel local refit moved appreciably from the saved pose';end
if G<opts.minTiles,U.messages{end+1}='too few independent tile blocks';end
if any(min((p-lb)./span,(ub-p)./span)<=opts.boundFraction),U.messages{end+1}='saved pose is at a bound';end
for k=1:G
    keep=tile~=groups(k);
    if nnz(keep)<20,continue,end
    fn=@(pp)local_residual(pp,xyz(keep,:),w(keep),qref(keep),qscale,rs,out.cfg);
    try
        [pk,~,info]=local_bounded_least_squares(fn,pFull,lb,ub,opt);
        U.leaveOneOutParams(k,:)=pk;U.exitflag(k)=info.exitflag;
        U.hitBound(k)=any(min((pk-lb)./span,(ub-pk)./span)<=opts.boundFraction);
    catch ME
        U.messages{end+1}=sprintf('tile %d refit failed: %s',groups(k),ME.message);
    end
end
valid=all(isfinite(U.leaveOneOutParams),2)&U.exitflag>0;
if ~all(valid),U.messages{end+1}='one or more tile refits failed; no incomplete jackknife reported';end
if any(U.hitBound),U.messages{end+1}='one or more tile refits hit a bound';end
if all(valid)&&G>=2
    dp=U.leaveOneOutParams-mean(U.leaveOneOutParams,1);
    C=((G-1)/G)*(dp.'*dp);
    U.covariance=C;U.sigma=sqrt(max(diag(C),0)).';
    U.correlation=C./(U.sigma(:)*U.sigma(:).');
    U.maxDeletionShift=max(abs(U.leaveOneOutParams-pFull),[],1);
end
U.reliable=isempty(U.messages);
end

function r=local_residual(p,xyz,w,qr,qs,scale,cfg)
w=w(:)/sum(w);r=sqrt(w).*asinh((local_q(p,xyz,qs)-qr(:))/scale);
r(end+1,1)=sqrt(max(local_tilt_prior_penalty(p,cfg),0));
end

function q=local_q(p,xyz,qs)
u=xyz(:,1)-p(1);v=xyz(:,2)-p(2);dz=xyz(:,3);
a=-sind(p(5))*u+cosd(p(5))*sind(p(4))*v+cosd(p(5))*cosd(p(4))*dz;
r2=u.^2+v.^2+dz.^2+p(3)^2+2*p(3)*a;
c=max(-1,min(1,(p(3)+a)./sqrt(max(r2,realmin))));q=qs*sqrt(max(0,(1-c)/2));
end

function [xBest, fBest, info] = local_bounded_least_squares(resFcn, x0, lb, ub, opt)
x0 = min(max(x0(:).', lb), ub);
span = ub - lb;
t0 = (x0 - lb) ./ span;
t0 = min(max(t0, 0), 1);
resT = @(t) resFcn(lb + t(:).' .* span);
solver = lower(char(opt.solver));
if strcmp(solver, 'auto')
    if exist('lsqnonlin','file') == 2
        solver = 'lsqnonlin';
    elseif exist('fmincon','file') == 2
        solver = 'fmincon';
    else
        solver = 'fminsearch';
    end
end

info = struct();
switch solver
    case 'lsqnonlin'
        if exist('lsqnonlin','file') ~= 2
            error('lsqnonlin was requested but is unavailable.');
        end
        options = optimoptions('lsqnonlin', 'Display','off', ...
            'Algorithm','trust-region-reflective', ...
            'MaxIterations', opt.maxIter, ...
            'MaxFunctionEvaluations', opt.maxFunEvals, ...
            'FiniteDifferenceType','forward', ...
            'StepTolerance', opt.stepTolerance, ...
            'FunctionTolerance', opt.functionTolerance, ...
            'OptimalityTolerance', opt.optimalityTolerance);
        [tBest, fBest, ~, exitflag, output] = lsqnonlin(resT, t0, zeros(size(t0)), ones(size(t0)), options);
        info.method = 'lsqnonlin';
    case 'fmincon'
        if exist('fmincon','file') ~= 2
            error('fmincon was requested but is unavailable.');
        end
        scalarObj = @(t) sum(resT(t).^2);
        options = optimoptions('fmincon', 'Display','off', 'Algorithm','interior-point', ...
            'MaxIterations', opt.maxIter, 'MaxFunctionEvaluations', opt.maxFunEvals, ...
            'StepTolerance', opt.stepTolerance, ...
            'FunctionTolerance', opt.functionTolerance, ...
            'OptimalityTolerance', opt.optimalityTolerance);
        [tBest, fBest, exitflag, output] = fmincon(scalarObj, t0, [], [], [], [], ...
            zeros(size(t0)), ones(size(t0)), [], options);
        info.method = 'fmincon';
    case {'fminsearch','nelder-mead'}
        scalarObj = @(t) sum(resT(t).^2);
        options = optimset('Display','off', 'MaxIter', opt.maxIter, ...
            'MaxFunEvals', opt.maxFunEvals, 'TolX', opt.stepTolerance, ...
            'TolFun', opt.functionTolerance);
        [tBest, fBest, exitflag, output] = local_fminsearchbnd( ...
            scalarObj, t0, zeros(size(t0)), ones(size(t0)), options);
        info.method = 'fminsearchbnd';
    otherwise
        error('cfg.opt.solver must be auto, lsqnonlin, fmincon, or fminsearch.');
end
xBest = lb + tBest(:).' .* span;
info.exitflag = exitflag;
info.output = output;
end

% ======================================================================
function [x, fval, exitflag, output] = local_fminsearchbnd(fun, x0, LB, UB, options)
% Lightweight bounded Nelder-Mead wrapper using sine transform.
x0 = x0(:).'; LB = LB(:).'; UB = UB(:).';
y0 = zeros(size(x0));
for i = 1:numel(x0)
    if isfinite(LB(i)) && isfinite(UB(i))
        t = 2*(x0(i)-LB(i))/(UB(i)-LB(i)) - 1;
        t = max(min(t, 0.999999), -0.999999);
        y0(i) = asin(t);
    else
        y0(i) = x0(i);
    end
end
wrap = @(y) fun(local_y_to_x(y, LB, UB));
[y, fval, exitflag, output] = fminsearch(wrap, y0, options);
x = local_y_to_x(y, LB, UB);
end

function x = local_y_to_x(y, LB, UB)
y = y(:).';
x = y;
for i = 1:numel(y)
    if isfinite(LB(i)) && isfinite(UB(i))
        x(i) = LB(i) + (UB(i)-LB(i)) * (sin(y(i)) + 1) / 2;
    elseif isfinite(LB(i))
        x(i) = LB(i) + exp(y(i));
    elseif isfinite(UB(i))
        x(i) = UB(i) - exp(y(i));
    end
end
end

% ======================================================================

function penalty = local_tilt_prior_penalty(P, cfg)
P = double(P);
if isempty(P)
    penalty = zeros(0,1);
    return
end
if cfg.prior.tiltPenaltyWeight <= 0 || strcmpi(cfg.prior.penaltyType,'none')
    penalty = zeros(size(P,1),1);
    return
end

tiltMag = hypot(P(:,4), P(:,5));
d = (tiltMag - cfg.prior.tiltDeg) / max(cfg.prior.tiltSigma_deg, eps);
switch lower(char(cfg.prior.penaltyType))
    case 'soft'
        penalty = cfg.prior.tiltPenaltyWeight * asinh(d).^2;
    case 'quadratic'
        penalty = cfg.prior.tiltPenaltyWeight * d.^2;
    case 'none'
        penalty = zeros(size(d));
    otherwise
        error('cfg.prior.penaltyType must be soft, quadratic, or none.');
end
if isfinite(cfg.prior.maxPenalty)
    penalty = min(penalty, max(cfg.prior.maxPenalty,0));
end
end

% ======================================================================
