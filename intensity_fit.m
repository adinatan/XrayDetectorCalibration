function [out,mask]=intensity_fit(I,pix,mask,group,cfg)
% Profile out linear nuisance parameters, then refine the bounded pose.
p0=cfg.initialP; w=cfg.halfWidth; sz=size(I);
E=cfg.beam.EkeV;
lut.step=.0005;
q=(0:lut.step:4*pi*E/12.398419843320026+2*lut.step).';
tab=strcmp(cfg.reference,'tabulated');
if tab
    [grid,curve,sigma]=read_reference(cfg.ref);
    lut.table=[grid curve];
    lut.I=[];
else
    lut.I=intensity_reference(q,cfg);
    assert(all(isfinite(lut.I)),'Invalid reference values.');
end
if cfg.blockSize>1
    [D,mask]=spatialMeans(I,mask,pix,group,cfg.blockSize);
    [~,g]=detector_forward(D.pix,p0,cfg,[]);
    use=g.forwardMask & g.qMap>=cfg.qRange(1) & g.qMap<=cfg.qRange(2);
    D=subset(D,use);
    idx=[]; % observations are block averages, not individual pixel samples
else
    idx=find(mask);
    idx=idx(randperm(numel(idx),min(numel(idx),3*cfg.nFit)));
    [~,g]=detector_forward(pix(idx,:),p0,cfg,[]);
    idx=idx(g.forwardMask & g.qMap>=cfg.qRange(1) & g.qMap<=cfg.qRange(2));
    idx=idx(1:min(numel(idx),cfg.nFit));
    D.pix=pix(idx,:);
    D.y=I(idx);
    D.tile=double(group(idx));
    D.weight=ones(size(D.y));
end
if tab
    % Bound ray direction changes over the whole search box. Never extrapolate.
    v=D.pix(:,1:3)-[p0(1:2) 0];
    radius=sqrt(sum(v.^2,2));
    delta=norm(w(1:3))+radius*sum(w(4:5))*pi/180+cfg.cellLength_mm/2;
    [~,g]=detector_forward(D.pix,p0,cfg,[]);
    a=g.twoThetaMap_deg*pi/180;
    % Use actual ray length for tilted detectors.
    distance=g.rayLength_mm;
    da=asin(min(1,delta./distance));
    scale=4*pi*E/12.398419843320026;
    use=delta<distance & scale*sin(max(0,a-da)/2)>=grid(1) & scale*sin(min(pi,a+da)/2)<=grid(end);
    D=subset(D,use);
    if ~isempty(idx), idx=idx(use); end
    if ~isempty(sigma)
        D.weight=D.weight./interp1(grid,sigma,g.qMap(use));
    end
elseif cfg.blockSize==1
    A=detector_forward(D.pix,p0,cfg,lut);
    ref=A(:,1);
    D.weight=1./sqrt(max(ref,median(ref)*.02));
end
out.blocks='modules';
if numel(unique(D.tile))==1
    D.tile=1+floor(mod(atan2(D.pix(:,2)-p0(2),D.pix(:,1)-p0(1)),2*pi)*12/(2*pi));
    out.blocks='azimuth sectors';
end
assert(numel(D.y)>=100,'Too few fit samples. Check q coverage, table margins, mask and block size.');
D.weight=D.weight/median(D.weight);
intensityScale=median(abs(D.y));
D.y=D.y/intensityScale;
assert(all(isfinite(D.y)),'Zero median signal. Check input normalization.');
small=subset(D,randperm(numel(D.y),min(cfg.nCoarse,numel(D.y))));
starts=zeros(5,5);
starts(:,3)=[0 -.45 .45 -.85 .85];
best=Inf;
for k=1:size(starts,1)
    [u,loss]=solve(starts(k,:),small,cfg,lut,8);
    if loss<best, best=loss; seed=u; end
end
[u,~,fit]=solve(seed,D,cfg,lut,25);
p=p0+w.*u;
if any(abs(u)>.995), warning('Pose at a bound. Check geometry, energy and background.'); end
if fit.beta(1)<=0, error('Nonpositive reference amplitude. Check subtraction and q coverage.'); end
if ~fit.converged, warning('Refinement did not converge. Inspect residuals.'); end
out.params=p;
out.fit=fit;
out.fit.pixelIndex=idx;
out.fit.xy_mm=D.pix(:,1:2);
out.fit.intensityScale=intensityScale;
out.fit.atBound=abs(u)>.995;
[~,fitGeometry]=detector_forward(D.pix,p,cfg,[]);
out.fit.q=fitGeometry.qMap;
out.fit.totalCorr=fitGeometry.totalCorr;
out.cfg=cfg;
out.input=struct('shape',sz,'zReference_um',cfg.geometry.zReference_um,'nFit',numel(D.y));
out.uncertainty=[];
if cfg.diagnostics.computeUncertainty
    groups=unique(D.tile); n=numel(groups);
    jk=nan(n,5);
    for k=1:n
        if n<2, break; end
        [uk,~,fk]=solve(u,subset(D,D.tile~=groups(k)),cfg,lut,30);
        if fk.converged && all(abs(uk)<.995) && fk.beta(1)>0
            jk(k,:)=p0+w.*uk;
        end
    end
    se=sqrt((n-1)/n*sum((jk-mean(jk,1)).^2,1));
    if any(~isfinite(se)), warning('Incomplete jackknife. SE unavailable.'); end
    out.uncertainty=struct('leaveOneOut',jk,'jackknifeSE',se,'groups',groups);
end
out.validation=struct('converged',fit.converged,'condition',fit.jacobianCondition, ...
    'atBound',any(out.fit.atBound),'weightedRMS',fit.weightedRMS);
end

function [D,mask]=spatialMeans(I,mask,pix,group,n)
% Group only within modules and ASICs. Clip isolated defects using local MAD.
sz=[size(I,1) size(I,2) size(I,3)];
assert(n==fix(n) && n>=4 && n<=min(sz(1:2)),'Invalid fit block size.');
nr=floor(sz(1)/n); nc=floor(sz(2)/n);
raw=reshape(1:numel(I),sz);
indices=reshape(raw(1:nr*n,1:nc*n,:),n,nr,n,nc,sz(3));
indices=reshape(permute(indices,[1 3 2 4 5]),n*n,[]);
indices=indices(:,sum(mask(indices),1)>=n*n/2);
ids=double(group(indices));
indices=indices(:,min(ids,[],1)==max(ids,[],1));
assert(~isempty(indices),'No valid blocks. Try blockSize=1.');
values=I(indices);
values(~mask(indices))=NaN;
% Use sorted finite values for column medians, including partially masked blocks.
centre=columnMedian(values);
spread=1.4826*columnMedian(abs(values-centre));
bad=abs(values-centre)>8*max(spread,eps);
mask(indices(bad))=false;
valid=mask(indices);
counts=sum(valid,1);
keep=counts>=n*n/2;
values(~valid)=0;
D.y=(sum(values(:,keep),1)./counts(keep)).';
D.tile=double(group(indices(1,keep))); D.tile=D.tile(:);
D.weight=sqrt(counts(keep).');
D.pix=zeros(nnz(keep),7);
for k=1:7
    v=reshape(pix(:,k),sz);
    v=v(indices);
    v(~valid)=0;
    D.pix(:,k)=(sum(v(:,keep),1)./counts(keep)).';
end
end

function med=columnMedian(a)
a(~isfinite(a))=Inf;
a=sort(a,1);
count=sum(isfinite(a),1);
offset=(0:size(a,2)-1)*size(a,1);
med=(a(offset+floor((count+1)/2))+a(offset+ceil((count+1)/2)))/2;
end

function part=subset(D,i)
part.pix=D.pix(i,:);
part.y=D.y(i);
part.weight=D.weight(i);
part.tile=D.tile(i);
end

function [u,loss,fit]=solve(u,D,cfg,lut,nSteps)
% Bounded damped Gauss-Newton, variable projection and robust reweighting.
lambda=.001;
fit.converged=false;
rw=ones(size(D.y));
for iter=1:nSteps
    r=residual(u,D,cfg,lut,rw);
    raw=r./rw;
    cutoff=max(1e-10,2.5*1.4826*median(abs(raw-median(raw))));
    rw=sqrt(min(1,cutoff./max(abs(raw),eps)));
    r=residual(u,D,cfg,lut,rw);
    J=zeros(numel(r),5);
    for j=1:5
        v=u;
        v(j)=v(j)+1e-5;
        J(:,j)=(residual(v,D,cfg,lut,rw)-r)/1e-5;
    end
    H=J.'*J;
    for trial=1:10
        step=-(H+lambda*diag(max(diag(H),eps)))\(J.'*r);
        v=max(-1,min(1,u+step.'));
        if norm(residual(v,D,cfg,lut,rw))<=norm(r)
            lambda=max(lambda/3,1e-9);
            break
        end
        lambda=lambda*10;
    end
    if trial==10 && norm(residual(v,D,cfg,lut,rw))>norm(r), break; end
    du=max(abs(v-u));
    u=v;
    if du<1e-6, fit.converged=true; break; end
end
[r,fit.beta,fit.model]=residual(u,D,cfg,lut,rw);
loss=median(abs(r./rw));
fit.iterations=iter;
fit.weightedRMS=sqrt(mean(r.^2));
fit.jacobianCondition=cond(J);
fit.measured=D.y;
fit.module=D.tile;
end

function [r,beta,model]=residual(u,D,cfg,lut,rw)
p=cfg.initialP+u.*cfg.halfWidth;
A=detector_forward(D.pix,p,cfg,lut);
wt=rw.*D.weight;
beta=(A.*wt)\(D.y.*wt);
model=A*beta;
r=(model-D.y).*wt;
end

