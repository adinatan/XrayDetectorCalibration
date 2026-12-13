function out=powder_fit(I,pix,mask,group,c)
% Multilevel CPU/GPU peak lookup followed by exact ring reassignment.
cfg=c.powder;
cfg.initialP=c.initialP; cfg.beam=c.beam;
cfg=local_set_cfg_bounds(cfg,c.initialP-c.halfWidth,c.initialP+c.halfWidth);
if ~cfg.search.autoExpandBounds
    cfg.search.absoluteLimits=[c.initialP(:)-c.halfWidth(:) c.initialP(:)+c.halfWidth(:)];
end
limit=min(c.qRange(2),4*pi*c.beam.EkeV/12.398419843320026);
cfg.ref.qGrid_Ainv=max(.001,c.qRange(1)):.0025:limit;
switch c.reference
    case 'lab6'
        assert(isfile(cfg.ref.cifFile),'LaB6 CIF file missing.');
    case 'cif'
        cfg.ref.cifFile=c.ref.file;
    otherwise
        [cfg.ref.qPeaks_Ainv,cfg.ref.peakI]=powder_lines(c,limit);
end
ref=local_make_reference(cfg);
layout=detector_layout(c.detector);
p=cfg.prep;
mask=mask & I>0;
if strcmp(c.detector,'epix2m'), mask=mask & I>=1;end
E=nan(size(I));
BW=false(size(I));
a=-p.backgroundRadiusPx:p.backgroundRadiusPx;
g=exp(-.5*(a/p.backgroundSigmaPx).^2); g=g/sum(g);
for t=1:size(I,3)
    v=I(:,:,t); m=mask(:,:,t); v(~m)=0;
    nr=size(I,1); nc=size(I,2);
    if strcmp(c.detector,'epix2m')
        nr=p.bankRows;nc=p.bankCols;
        if size(I,1)==352, nr=p.bankCols; nc=p.bankRows; end
        assert(mod(size(I,1),nr)==0 && mod(size(I,2),nc)==0,'Bank dimensions must divide the ePix panel.');
    elseif ~layout.mapped
        v=log1p(v);
    end
    for r=1:nr:size(I,1)
        for col=1:nc:size(I,2)
            ir=r:r+nr-1; ic=col:col+nc-1;
            den=conv2(g',g,double(m(ir,ic)),'same');
            E(ir,ic,t)=v(ir,ic)-conv2(g',g,v(ir,ic),'same')./max(den,eps);
        end
    end
    a=E(:,:,t); vals=a(m);
    if isempty(vals), continue; end
    centre=median(vals);
    level=max([0 centre+p.thresholdSigma*1.4826*median(abs(vals-centre)) local_prctile(vals,p.thresholdPercentile)]);
    b=m & a>level;
    BW(:,:,t)=b & conv2(double(b),ones(3),'same')>=p.minObjectPixels;
end
idx=find(BW); assert(numel(idx)>=100,'Insufficient powder arcs. Check masks and exposure.');
tiles=unique(group(idx)); n=numel(tiles);
if n==1
    group=reshape(1+floor(mod(atan2(pix(:,2)-c.initialP(2),pix(:,1)-c.initialP(1)),2*pi)*12/(2*pi)),size(I));
    tiles=unique(group(idx)); n=numel(tiles);
    out.blocks='azimuth sectors';
else
    out.blocks='modules';
end
selected=[]; w=[];
for k=1:n
    ids=idx(group(idx)==tiles(k));
    [~,ord]=sort(atan2(pix(ids,2)-c.initialP(2),pix(ids,1)-c.initialP(1)));
    ids=ids(ord(round(linspace(1,numel(ids),min(numel(ids),ceil(p.maxScorePixels/n))))));
    ids=ids(:); contrast=E(ids);
    selected=[selected;ids]; 
    w=[w;min(contrast/max(local_prctile(contrast,95),eps),1)]; 
end
w=p.weightOffset+(1-p.weightOffset)*w;
pts=struct('x',pix(selected,1),'y',pix(selected,2),'z',pix(selected,3),'w',w, ...
    'linearIndex',selected,'tile',double(group(selected)));
pts=local_subset_points(pts,p.maxScorePixels);
small=local_subset_points(pts,cfg.lut.coarsePointCount);
compute=local_resolve_compute(cfg.compute);
[coarse,fit,compute,history,cfg]=local_robust_search(small,pts,ref,struct(),cfg,compute);
out.params=fit.bestP;
out.fit=fit; out.coarse=coarse;out.compute=compute;out.searchHistory=history;
out.scorePoints=pts; out.reference=ref;
out.validation=local_quality(fit,coarse,pts,ref,cfg);
out.fit.converged=out.validation.optimizerConverged;
out.fit.atBound=out.validation.nearBound;
out.uncertainty=[];
if c.diagnostics.computeUncertainty
    out.cfg=cfg;
    opts=struct('boundFraction',1e-4,'minTiles',min(6,n),'maxFullRefitStepFraction',1e-3);
    out.uncertainty=powder_jackknife(out,opts);
    out.uncertainty.jackknifeSE=out.uncertainty.sigma;
    out.uncertainty.leaveOneOut=out.uncertainty.leaveOneOutParams;
end
if ~out.validation.accepted, warning('%s',strjoin(out.validation.messages,'; ')); end
end

function p=local_subset_points(p,n)
if n<=0||numel(p.x)<=n,return,end
% Existing point order is stratified by tile and physical angle.
i=unique(round(linspace(1,numel(p.x),n)));f=fieldnames(p);
for k=1:numel(f),p.(f{k})=p.(f{k})(i);p.(f{k})=p.(f{k})(:);end
end

function ref=local_make_reference(cfg)
q=cfg.ref.qPeaks_Ainv;I=cfg.ref.peakI;E=cfg.beam.EkeV;
if isempty(q)
    f=cfg.ref.powderFcn;
    if ischar(f)||isstring(f)
        assert(exist(char(f),'file')==2,'Missing %s.m. Add its folder or set cfg.ref.powderFcn.',char(f));
        f=str2func(char(f));
    end
    assert(isa(f,'function_handle'),'powderFcn must be a function name/handle.');
    cif=cfg.ref.cifFile;assert(exist(cif,'file')==2,'CIF not found: %s',cif);
    o=struct;o.twoThetaGrid_deg=0.05:0.02:120;o.qGrid_Ainv=cfg.ref.qGrid_Ainv;
    o.profile=struct('widthModel','fixed','fixedFWHM_deg',0.08,'shape','pvoigt','eta',0.35);
    o.corrections=struct('useLorentz',true,'usePolarization',false);o.verbose=false;
    o=local_merge_struct(o,cfg.ref.powderOptions);
    powder=f(cif,E,o); % Errors are intentionally not hidden by a fallback.
    assert(isstruct(powder)&&isfield(powder,'linesMerged'),'Reference function must return .linesMerged.Q_Ainv and .I; use an adapter if needed.');
    q=powder.linesMerged.Q_Ainv;I=powder.linesMerged.I;
    source=sprintf('%s(%s, %.7g keV)',func2str(f),cif,E);
else
    source='explicit cfg.ref.qPeaks_Ainv';
    if isempty(I),I=ones(size(q));end
end
q=double(q(:));I=double(I(:));assert(numel(q)==numel(I),'Reference Q/I sizes differ.');
qgrid=cfg.ref.qGrid_Ainv(:);lambda=12.398419843320026/E;
keep=isfinite(q)&isfinite(I)&I>0&q>=min(qgrid)&q<=max(qgrid)&q*lambda/(4*pi)<1;
q=q(keep);I=I(keep);assert(~isempty(q),'No reference peaks in requested Q range.');
[q,~,j]=unique(q);I=accumarray(j,I);I=I/max(I);
keep=I>=cfg.ref.minRelPeakI;q=q(keep);I=I(keep);
assert(numel(q)>=4,'Need at least four reference lines.');
profile=zeros(size(qgrid));
for k=1:numel(q),profile=profile+I(k)*local_gaussian_fwhm(qgrid,q(k),cfg.ref.profileFwhmQ_Ainv);end
ref=struct('lambda_A',lambda,'qGrid_Ainv',qgrid,'qPeaks_Ainv',q, ...
    'peakI',I,'profile',profile/max(profile),'sourceText',source, ...
    'qMidEdges_Ainv',[-Inf;(q(1:end-1)+q(2:end))/2;Inf]);
end

function qc=local_quality(fit,coarse,pts,ref,cfg)
a=fit.bestAssignment;id=a.keep;
qc=struct;qc.assignedFraction=nnz(id)/numel(id);qc.nLines=numel(unique(a.idxNearest(id)));
qc.nTiles=numel(unique(pts.tile(id)));qc.peakScore=fit.bestPeakScore;qc.wrms_Ainv=a.wrms_Ainv;
phi=atan2(pts.y-fit.bestP(2),pts.x-fit.bestP(1));
s=bin_index(phi,linspace(-pi,pi,cfg.validation.nAzimuthSectors+1));
qc.nAzimuthSectors=numel(unique(s(id)));
qc.nearBound= min((fit.bestP-coarse.lb)./(coarse.ub-coarse.lb), ...
    (coarse.ub-fit.bestP)./(coarse.ub-coarse.lb))<cfg.search.edgeFraction;
qc.messages={};
info=fit.allInfo{fit.bestIndex};info=info(~cellfun(@isempty,info));
qc.optimizerConverged=~isempty(info)&&info{end}.exitflag>0;
if ~qc.optimizerConverged,qc.messages{end+1}='optimizer did not report convergence';end
if qc.peakScore<cfg.search.minAcceptablePeakScore,qc.messages{end+1}='low all-point peak score';end
if qc.wrms_Ainv>cfg.search.maxAcceptableWRMS_Ainv,qc.messages{end+1}='large assigned Q residual';end
if qc.assignedFraction<cfg.validation.minAssignedFraction,qc.messages{end+1}='too few assigned ring pixels';end
if qc.nLines<cfg.validation.minLines,qc.messages{end+1}='too few distinct powder lines';end
if qc.nTiles<cfg.validation.minTiles,qc.messages{end+1}='insufficient tile coverage';end
if qc.nAzimuthSectors<cfg.validation.minAzimuthSectors,qc.messages{end+1}='insufficient angular coverage';end
if any(qc.nearBound),qc.messages{end+1}='solution near a search bound';end
qc.accepted=isempty(qc.messages);
res=a.qCalc-ref.qPeaks_Ainv(a.idxNearest);qc.residualPerSelectedPixel_Ainv=res;
qc.tileMedianDQ_Ainv=nan(max(pts.tile),1);qc.tileWRMS_Ainv=nan(max(pts.tile),1);qc.tileN=zeros(max(pts.tile),1);
for t=1:max(pts.tile)
    j=id&pts.tile==t;qc.tileN(t)=nnz(j);
    if any(j),qc.tileMedianDQ_Ainv(t)=median(res(j));qc.tileWRMS_Ainv(t)=sqrt(mean(res(j).^2));end
end
qc.note='Quality gates are diagnostics, not proof of absolute calibration. Energy/lattice scale and survey errors are not included in WRMS.';
end

function [coarseBest, fitBest, computeInfo, history, cfgBest] = local_robust_search( ...
    ptsCoarse, ptsFull, ref, det, cfg, computeInfo)

cfgRound = cfg;
if cfg.search.enforceMinimumGlobalCandidates
    cfgRound.lut.nGlobal = max(cfgRound.lut.nGlobal, ...
        round(cfg.search.minimumGlobalCandidates));
end
history = repmat(struct( ...
    'round',[], 'bounds',[], 'nGlobal',[], 'lutTime_s',[], ...
    'refineTime_s',[], 'bestP',[], 'bestScore',[], 'peakScore',[], ...
    'wrms_Ainv',[], 'nAssigned',[], 'action','', 'reason',''), 0, 1);

coarseBest = [];
fitBest = [];
cfgBest = cfg;
bestMetric = -Inf;

nRounds = 1;
if cfg.search.autoExpandBounds || cfg.search.resampleOnLowScore
    nRounds = max(1, round(cfg.search.maxRounds));
end

for iRound = 1:nRounds
    [lbRound, ubRound] = local_global_bounds(cfgRound);
    fprintf('\n============================================================\n');
    fprintf('Robust search round %d/%d\n', iRound, nRounds);
    fprintf('  bounds lower = [%s]\n', num2str(lbRound,' %.5g'));
    fprintf('  bounds upper = [%s]\n', num2str(ubRound,' %.5g'));
    fprintf('  nGlobal = %d; prior hard-bound constraint = %d\n', ...
        cfgRound.lut.nGlobal, logical(cfgRound.prior.constrainBounds));

    t0 = tic;
    [coarseRound, computeInfo] = local_lut_search( ...
        ptsCoarse, ptsFull, ref, det, cfgRound, computeInfo);
    lutTime = toc(t0);

    t0 = tic;
    fitRound = local_refine_from_lut(coarseRound, ptsFull, ref, det, cfgRound);
    refineTime = toc(t0);

    wrms = fitRound.bestAssignment.wrms_Ainv;
    peakScore = fitRound.bestPeakScore;
    metric = fitRound.bestScore;

    h = struct();
    h.round = iRound;
    h.bounds = [coarseRound.lb(:), coarseRound.ub(:)];
    h.nGlobal = cfgRound.lut.nGlobal;
    h.lutTime_s = lutTime;
    h.refineTime_s = refineTime;
    h.bestP = fitRound.bestP;
    h.bestScore = fitRound.bestScore;
    h.peakScore = peakScore;
    h.wrms_Ainv = wrms;
    h.nAssigned = nnz(fitRound.bestAssignment.keep);
    h.action = '';
    h.reason = '';

    if metric > bestMetric || isempty(fitBest)
        bestMetric = metric;
        coarseBest = coarseRound;
        fitBest = fitRound;
        cfgBest = cfgRound;
    end

    [continueSearch, cfgNext, action, reason] = local_next_search_round( ...
        fitRound, coarseRound, cfgRound, iRound, nRounds);
    h.action = action;
    h.reason = reason;
    history(end+1,1) = h;

    fprintf('Round %d result: peak score %.6f, WRMS %.5f A^-1, p=[%s]\n', ...
        iRound, peakScore, wrms, num2str(fitRound.bestP,' %+.4f'));
    if ~isempty(action)
        fprintf('Next action: %s. %s\n', action, reason);
    end

    if ~continueSearch
        break
    end
    cfgRound = cfgNext;
end

if isempty(fitBest)
    error('Robust search did not produce a valid fitted candidate.');
end
end

% ======================================================================
function [continueSearch, cfgNext, action, reason] = local_next_search_round( ...
    fit, coarse, cfg, iRound, nRounds)

continueSearch = false;
cfgNext = cfg;
action = '';
reason = '';

if iRound >= nRounds
    return
end

p = fit.bestP(:).';
lb = coarse.lb(:).';
ub = coarse.ub(:).';
span = max(ub-lb, eps);
fLo = (p-lb)./span;
fHi = (ub-p)./span;

peakLow = fit.bestPeakScore < cfg.search.minAcceptablePeakScore;
wrmsHigh = fit.bestAssignment.wrms_Ainv > cfg.search.maxAcceptableWRMS_Ainv;
qualityLow = peakLow || wrmsHigh;

nearLo = fLo <= cfg.search.edgeFraction;
nearHi = fHi <= cfg.search.edgeFraction;
hardLo = fLo <= cfg.search.hardEdgeFraction;
hardHi = fHi <= cfg.search.hardEdgeFraction;

expandLo = hardLo | (qualityLow & nearLo);
expandHi = hardHi | (qualityLow & nearHi);
canExpand = logical(cfg.search.expandParameters(:).');
expandLo = expandLo & canExpand;
expandHi = expandHi & canExpand;

if cfg.prior.constrainBounds
    expandLo(4:5) = false;
    expandHi(4:5) = false;
end

if cfg.search.autoExpandBounds && any(expandLo | expandHi)
    frac = local_expand_to_five(cfg.search.expandFraction, 'cfg.search.expandFraction');
    absLim = double(cfg.search.absoluteLimits);
    if ~isequal(size(absLim),[5 2])
        error('cfg.search.absoluteLimits must be a 5-by-2 matrix.');
    end

    newLb = lb;
    newUb = ub;
    for j = 1:5
        if expandLo(j)
            newLb(j) = max(absLim(j,1), lb(j) - frac(j)*span(j));
        end
        if expandHi(j)
            newUb(j) = min(absLim(j,2), ub(j) + frac(j)*span(j));
        end
    end

    if any(newLb < lb) || any(newUb > ub)
        cfgNext = local_set_cfg_bounds(cfgNext, newLb, newUb);
        cfgNext.lut.sobolSkipOffset = cfg.lut.sobolSkipOffset + ...
            cfg.lut.nGlobal + 1000000*iRound;
        continueSearch = true;
        action = 'expand bounds';
        names = {'beamX','beamY','z','thetaX','thetaY'};
        parts = {};
        for j = 1:5
            if expandLo(j)
                parts{end+1} = sprintf('%s lower', names{j});
            end
            if expandHi(j)
                parts{end+1} = sprintf('%s upper', names{j});
            end
        end
        reason = sprintf('fit/seed evidence is near %s; qualityLow=%d', ...
            strjoin(parts, ', '), qualityLow);
        return
    end
end

if qualityLow && cfg.search.resampleOnLowScore
    cfgNext.lut.nGlobal = max(cfg.lut.nGlobal+1, ...
        ceil(cfg.lut.nGlobal * cfg.search.samplingGrowth));
    cfgNext.lut.globalFullRescoreTopK = max(cfg.lut.globalFullRescoreTopK, ...
        ceil(cfg.lut.globalFullRescoreTopK * sqrt(cfg.search.samplingGrowth)));
    cfgNext.lut.sobolSkipOffset = cfg.lut.sobolSkipOffset + ...
        cfg.lut.nGlobal + 1000000*iRound;
    % poor fit should not be repeatedly pulled toward an incorrect guess.
    cfgNext.prior.tiltPenaltyWeight = 0.5 * cfg.prior.tiltPenaltyWeight;
    continueSearch = true;
    action = 'increase sampling';
    reason = sprintf('peakScore %.4f (target %.4f), WRMS %.5f (target %.5f)', ...
        fit.bestPeakScore, cfg.search.minAcceptablePeakScore, ...
        fit.bestAssignment.wrms_Ainv, cfg.search.maxAcceptableWRMS_Ainv);
end
end

% ======================================================================
function v = local_expand_to_five(vIn, name)
v = double(vIn(:).');
if isscalar(v)
    v = repmat(v,1,5);
elseif numel(v) ~= 5
    error('%s must be scalar or contain five values.', name);
end
end

% ======================================================================
function cfg = local_set_cfg_bounds(cfg, lb, ub)
cfg.bounds.beamX_mm = [lb(1) ub(1)];
cfg.bounds.beamY_mm = [lb(2) ub(2)];
cfg.bounds.zBeam_mm = [lb(3) ub(3)];
cfg.bounds.thetaX_deg = [lb(4) ub(4)];
cfg.bounds.thetaY_deg = [lb(5) ub(5)];
end

% ======================================================================
function [coarse, computeInfo] = local_lut_search(ptsCoarse, ptsFull, ref, det, cfg, computeInfo)
[lb, ub] = local_global_bounds(cfg);

Gprior = local_prior_grid_candidates(lb, ub, cfg);
Ggrid = zeros(0,5);
if cfg.lut.useGridIfSmall
    xVec = lb(1):cfg.lut.gridStep(1):ub(1);
    yVec = lb(2):cfg.lut.gridStep(2):ub(2);
    zVec = lb(3):cfg.lut.gridStep(3):ub(3);
    txVec = lb(4):cfg.lut.gridStep(4):ub(4);
    tyVec = lb(5):cfg.lut.gridStep(5):ub(5);
    nGrid = numel(xVec)*numel(yVec)*numel(zVec)*numel(txVec)*numel(tyVec);
    if nGrid <= cfg.lut.maxGridCandidates
        [X,Y,Z,TX,TY] = ndgrid(xVec,yVec,zVec,txVec,tyVec);
        Ggrid = [X(:) Y(:) Z(:) TX(:) TY(:)];
    else
        fprintf('Skipping full grid (%d candidates > maxGridCandidates %d); using anchor grid + Sobol LUT.\n', ...
            nGrid, cfg.lut.maxGridCandidates);
    end
end

skip0 = cfg.lut.sobolSkipOffset;
Grand = local_candidate_cloud(lb, ub, cfg.lut.nGlobal, skip0);
if ~isempty(cfg.initialP)
    Gprior = [Gprior; min(max(cfg.initialP(:).',lb),ub)];
end
Gglobal = [Gprior; Ggrid; Grand];
sourceGlobal = [ones(size(Gprior,1),1,'uint8'); ...
    4*ones(size(Ggrid,1),1,'uint8'); 2*ones(size(Grand,1),1,'uint8')];

hitLookup = local_build_peak_hit_lookup(ref, cfg);
scorerCoarse = local_prepare_scorer(ptsCoarse, ref, det, cfg, computeInfo, hitLookup);
scorerFull = local_prepare_scorer(ptsFull, ref, det, cfg, computeInfo, hitLookup);

if strcmp(computeInfo.activeDevice, 'auto')
    nBench = min(size(Gglobal,1), cfg.compute.autoBenchmarkCandidates);
    try
        computeInfo = local_auto_select_device(computeInfo, Gglobal(1:nBench,:), scorerCoarse, cfg);
    catch ME
        warning('GPU auto benchmark failed; using CPU: %s',ME.message);
        computeInfo.activeDevice='cpu';
    end
end

fprintf('\nGlobal LUT: evaluating %d candidates with %d coarse pixels on %s.\n', ...
    size(Gglobal,1), numel(ptsCoarse.x), computeInfo.activeDevice);
[scoresGlobalApprox, computeInfo.activeDevice] = local_score_candidate_matrix( ...
    Gglobal, scorerCoarse, cfg, computeInfo.activeDevice, cfg.lut.progressEvery);

[~, orderApprox] = sort(scoresGlobalApprox, 'descend');
nRescoreGlobal = min(cfg.lut.globalFullRescoreTopK, numel(orderApprox));
idxGlobalExact = orderApprox(1:nRescoreGlobal);
fprintf('Exact full-pixel rescoring of top %d global candidates on CPU.\n', nRescoreGlobal);
scoresGlobalExact = local_score_candidate_matrix_exact_cpu( ...
    Gglobal(idxGlobalExact,:), scorerFull, cfg, cfg.lut.progressEvery);

[~, orderGlobalExact] = sort(scoresGlobalExact, 'descend');
idxSeedPool = idxGlobalExact(orderGlobalExact);

[halfWidthLevels, nSeedLevels, nPerSeedLevels, nRescoreLevels, minDistLevels] = ...
    local_lut_level_settings(cfg);
nLevels = size(halfWidthLevels,1);

nSeed0 = nSeedLevels(1);
idxSeeds = local_select_distinct_indices(Gglobal, idxSeedPool, nSeed0, ...
    halfWidthLevels(1,:), minDistLevels(1));
seedP = Gglobal(idxSeeds,:);

allP = Gglobal;
allScores = scoresGlobalApprox;
allSource = sourceGlobal;

Pexact = Gglobal(idxGlobalExact,:);
Sexact = scoresGlobalExact;
SexactSource = sourceGlobal(idxGlobalExact);

localPByLevel = cell(nLevels,1);
localApproxScoresByLevel = cell(nLevels,1);
localExactPByLevel = cell(nLevels,1);
localExactScoresByLevel = cell(nLevels,1);
seedPByLevel = cell(nLevels+1,1);
seedPByLevel{1} = seedP;

for iLevel = 1:nLevels
    hw = halfWidthLevels(iLevel,:);
    nPerSeed = nPerSeedLevels(iLevel);
    nSeedsHere = min(nSeedLevels(iLevel), size(seedP,1));
    seedP = seedP(1:nSeedsHere,:);

    Glocal = zeros(0,5);
    for k = 1:nSeedsHere
        p0 = seedP(k,:);
        lbLoc = max(lb, p0 - hw);
        ubLoc = min(ub, p0 + hw);
        skip = skip0 + 100000*iLevel + k*(nPerSeed + 4096);
        Glocal = [Glocal; local_candidate_cloud(lbLoc, ubLoc, nPerSeed, skip)];
    end

    if isempty(Glocal)
        break
    end

    fprintf('Local LUT level %d/%d: %d candidates around %d seeds, half-width [%s], on %s.\n', ...
        iLevel, nLevels, size(Glocal,1), nSeedsHere, num2str(hw,' %.3g'), computeInfo.activeDevice);

    [scoresLocalApprox, computeInfo.activeDevice] = local_score_candidate_matrix( ...
        Glocal, scorerFull, cfg, computeInfo.activeDevice, cfg.lut.progressEvery);

    [~, orderLocalApprox] = sort(scoresLocalApprox, 'descend');
    nRescoreLocal = min(nRescoreLevels(iLevel), numel(orderLocalApprox));
    idxLocalExact = orderLocalApprox(1:nRescoreLocal);
    fprintf('Exact full-pixel rescoring of top %d candidates from local level %d.\n', ...
        nRescoreLocal, iLevel);
    scoresLocalExact = local_score_candidate_matrix_exact_cpu( ...
        Glocal(idxLocalExact,:), scorerFull, cfg, cfg.lut.progressEvery);

    PlevelExact = Glocal(idxLocalExact,:);
    [~, orderLevelExact] = sort(scoresLocalExact, 'descend');

    allP = [allP; Glocal];
    allScores = [allScores; scoresLocalApprox];
    allSource = [allSource; repmat(uint8(4+iLevel), size(Glocal,1), 1)];

    Pexact = [Pexact; PlevelExact];
    Sexact = [Sexact; scoresLocalExact];
    SexactSource = [SexactSource; repmat(uint8(4+iLevel), numel(scoresLocalExact), 1)];

    localPByLevel{iLevel} = Glocal;
    localApproxScoresByLevel{iLevel} = scoresLocalApprox;
    localExactPByLevel{iLevel} = PlevelExact;
    localExactScoresByLevel{iLevel} = scoresLocalExact;

    if iLevel < nLevels
        nSeedNext = nSeedLevels(iLevel+1);
        idxNext = local_select_distinct_indices(PlevelExact, orderLevelExact, nSeedNext, ...
            halfWidthLevels(iLevel+1,:), minDistLevels(iLevel+1));
        seedP = PlevelExact(idxNext,:);
        seedPByLevel{iLevel+1} = seedP;
    end
end

[Pexact, ia] = unique(round(Pexact*1e10)/1e10, 'rows', 'stable');
Sexact = Sexact(ia);
SexactSource = SexactSource(ia);
[sSortedExact, orderExact] = sort(Sexact, 'descend');
topK = min(cfg.lut.topK, numel(orderExact));

coarse = struct();
coarse.allP = allP;
coarse.allScores = allScores;
coarse.allSourceCode = allSource;
coarse.sortedScores = sort(allScores, 'descend');
coarse.exactP = Pexact;
coarse.exactScores = Sexact;
coarse.exactSourceCode = SexactSource;
coarse.exactOrder = orderExact;
coarse.sortedExactScores = sSortedExact;
coarse.topP = Pexact(orderExact(1:topK),:);
coarse.topScores = sSortedExact(1:topK);
coarse.lb = lb;
coarse.ub = ub;
coarse.seedPByLevel = seedPByLevel;
coarse.localPByLevel = localPByLevel;
coarse.localApproxScoresByLevel = localApproxScoresByLevel;
coarse.localExactPByLevel = localExactPByLevel;
coarse.localExactScoresByLevel = localExactScoresByLevel;
coarse.nGlobalCandidates = size(Gglobal,1);
coarse.nLocalCandidates = size(allP,1) - size(Gglobal,1);
coarse.computeDevice = computeInfo.activeDevice;

fprintf('\nTop exact LUT candidates:\n');
for k = 1:min(10, topK)
    p = coarse.topP(k,:);
    fprintf('  %2d score %.6f  p=[%+.2f %+.2f %+.2f  %+.2f %+.2f]\n', ...
        k, coarse.topScores(k), p);
end
end

% ======================================================================
function [halfWidths, nSeeds, nPerSeed, nRescore, minDistance] = local_lut_level_settings(cfg)
halfWidths = double(cfg.lut.localHalfWidth);
if isvector(halfWidths)
    if numel(halfWidths) ~= 5
        error('cfg.lut.localHalfWidth must have 5 columns.');
    end
    halfWidths = reshape(halfWidths,1,5);
elseif size(halfWidths,2) ~= 5
    error('cfg.lut.localHalfWidth must have 5 columns.');
end
nLevels = size(halfWidths,1);
nSeeds = local_repeat_level_value(cfg.lut.nLocalSeeds, nLevels, 'cfg.lut.nLocalSeeds');
nPerSeed = local_repeat_level_value(cfg.lut.nLocalPerSeed, nLevels, 'cfg.lut.nLocalPerSeed');
nRescore = local_repeat_level_value(cfg.lut.localFullRescoreTopK, nLevels, ...
    'cfg.lut.localFullRescoreTopK');
minDistance = local_repeat_level_value(cfg.lut.seedMinDistance, nLevels, ...
    'cfg.lut.seedMinDistance');

nSeeds = max(1, round(nSeeds));
nPerSeed = max(1, round(nPerSeed));
nRescore = max(1, round(nRescore));
minDistance = max(0, minDistance);
end

% ======================================================================
function v = local_repeat_level_value(vIn, nLevels, name)
v = double(vIn(:).');
if isscalar(v)
    v = repmat(v,1,nLevels);
elseif numel(v) ~= nLevels
    error('%s must be scalar or have one value per local LUT level.', name);
end
end

% ======================================================================
function lookup = local_build_peak_hit_lookup(ref, cfg)
dq = cfg.compute.hitLookupDQ_Ainv;
if ~isscalar(dq) || ~isfinite(dq) || dq <= 0
    error('cfg.compute.hitLookupDQ_Ainv must be a positive scalar.');
end
qMax = max([ref.qGrid_Ainv(:); ref.qPeaks_Ainv(:)]) + 5*cfg.lut.peakSigmaQ_Ainv;
qGrid = (0:dq:qMax).';
[dmin, ~] = local_nearest_q(qGrid, ref.qPeaks_Ainv, ref.qMidEdges_Ainv);
hit = exp(-0.5 * (dmin / cfg.lut.peakSigmaQ_Ainv).^2);
lookup = struct('dq', dq, 'invDQ', 1/dq, 'qMax', qGrid(end), 'hitDouble', hit(:));
end

% ======================================================================
function scorer = local_prepare_scorer(pts, ref, det, cfg, computeInfo, lookup)
w = double(pts.w(:));
w = w / max(sum(w), eps);
scorer = struct();
scorer.x = double(pts.x(:).');
scorer.y = double(pts.y(:).');
scorer.w = w;
scorer.z = double(pts.z(:).');
scorer.qScale = 4*pi/ref.lambda_A;
scorer.qRef = ref.qPeaks_Ainv(:);
scorer.qMidEdges = ref.qMidEdges_Ainv(:);
scorer.lookup = lookup;
scorer.nPoints = numel(pts.x);
scorer.hasGPU = false;

if computeInfo.gpuAvailable && ~strcmp(computeInfo.requestedDevice, 'cpu')
    try
        switch lower(char(cfg.compute.gpuPrecision))
            case 'double'
                castFcn = @double;
            otherwise
                castFcn = @single;
        end
        scorer.gx = gpuArray(castFcn(scorer.x));
        scorer.gy = gpuArray(castFcn(scorer.y));
        scorer.gw = gpuArray(castFcn(scorer.w));
        scorer.gHit = gpuArray(castFcn(lookup.hitDouble));
        scorer.gz = gpuArray(castFcn(scorer.z));
        scorer.gQScale = castFcn(scorer.qScale);
        scorer.gInvDQ = castFcn(lookup.invDQ);
        scorer.gNLut = numel(lookup.hitDouble);
        scorer.hasGPU = true;
    catch ME
        warning('GPU scorer initialization failed; CPU will be used: %s', ME.message);
        scorer.hasGPU = false;
    end
end
end

% ======================================================================
function [scores, activeDevice] = local_score_candidate_matrix(G, scorer, cfg, activeDevice, progressEvery)
activeDevice = lower(char(activeDevice));
if strcmp(activeDevice, 'gpu')
    try
        scores = local_score_candidate_matrix_gpu(G, scorer, cfg, progressEvery);
        return
    catch ME
        warning('GPU LUT scoring failed; falling back to CPU: %s', ME.message);
        activeDevice = 'cpu';
    end
end
scores = local_score_candidate_matrix_cpu(G, scorer, cfg, progressEvery);
end

% ======================================================================
function scores = local_score_candidate_matrix_cpu(G, scorer, cfg, progressEvery)
n = size(G,1);
blockSize = max(1, round(cfg.compute.cpuBlockCandidates));
nBlocks = ceil(n/blockSize);
useParallel = local_use_parallel_cpu(cfg.compute.cpuParallel);
scorerCPU = local_strip_gpu_fields(scorer);

if useParallel && nBlocks > 1
    blockScores = cell(nBlocks,1);
    parfor ib = 1:nBlocks
        i1 = (ib-1)*blockSize + 1;
        i2 = min(n, ib*blockSize);
        blockScores{ib} = local_score_candidate_block_cpu(G(i1:i2,:), scorerCPU, cfg);
    end
    scores = vertcat(blockScores{:});
    if progressEvery > 0
        fprintf('  evaluated %6d / %6d, current best %.6f\n', n, n, max(scores));
    end
else
    scores = -Inf(n,1);
    nextReport = progressEvery;
    for ib = 1:nBlocks
        i1 = (ib-1)*blockSize + 1;
        i2 = min(n, ib*blockSize);
        scores(i1:i2) = local_score_candidate_block_cpu(G(i1:i2,:), scorerCPU, cfg);
        if progressEvery > 0 && (i2 >= nextReport || i2 == n)
            fprintf('  evaluated %6d / %6d, current best %.6f\n', i2, n, max(scores(1:i2)));
            nextReport = nextReport + progressEvery;
        end
    end
end
end

% ======================================================================
function scorerCPU = local_strip_gpu_fields(scorer)
scorerCPU = scorer;
names = fieldnames(scorerCPU);
remove = startsWith(names, 'g') | strcmp(names, 'hasGPU');
if any(remove)
    scorerCPU = rmfield(scorerCPU, names(remove));
end
end

% ======================================================================
function scores = local_score_candidate_block_cpu(Gb, scorer, cfg)
q = local_q_old_candidate_block(Gb, scorer.x, scorer.y, scorer.z, scorer.qScale);
idx = round(q * scorer.lookup.invDQ) + 1;
inRange = idx >= 1 & idx <= numel(scorer.lookup.hitDouble);
idx = min(max(idx, 1), numel(scorer.lookup.hitDouble));
hit = scorer.lookup.hitDouble(idx);
hit(~inRange) = 0;
scores = hit * scorer.w;
scores = local_apply_tilt_prior(scores, Gb, cfg);
end

% ======================================================================
function scores = local_score_candidate_matrix_gpu(G, scorer, cfg, progressEvery)
if ~scorer.hasGPU
    error('GPU scorer was not initialized.');
end
n = size(G,1);
blockSize = max(1, round(cfg.compute.gpuBlockCandidates));
nBlocks = ceil(n/blockSize);
scores = -Inf(n,1);
nextReport = progressEvery;
gdev = gpuDevice;

for ib = 1:nBlocks
    i1 = (ib-1)*blockSize + 1;
    i2 = min(n, ib*blockSize);
    switch lower(char(cfg.compute.gpuPrecision))
        case 'double'
            gG = gpuArray(double(G(i1:i2,:)));
        otherwise
            gG = gpuArray(single(G(i1:i2,:)));
    end
    q = local_q_old_candidate_block_gpu(gG, scorer);
    idx = round(q .* scorer.gInvDQ) + 1;
    inRange = idx >= 1 & idx <= scorer.gNLut;
    idx = min(max(idx, 1), scorer.gNLut);
    hit = scorer.gHit(idx) .* inRange;
    s = hit * scorer.gw;
    s = gather(s);
    scores(i1:i2) = local_apply_tilt_prior(double(s), G(i1:i2,:), cfg);
    if progressEvery > 0 && (i2 >= nextReport || i2 == n)
        wait(gdev);
        fprintf('  evaluated %6d / %6d, current best %.6f\n', i2, n, max(scores(1:i2)));
        nextReport = nextReport + progressEvery;
    end
end
wait(gdev);
end

% ======================================================================
function scores = local_score_candidate_matrix_exact_cpu(G, scorer, cfg, progressEvery)
n = size(G,1);
blockSize = max(1, min(round(cfg.compute.cpuBlockCandidates), 512));
nBlocks = ceil(n/blockSize);
scores = -Inf(n,1);
nextReport = progressEvery;
for ib = 1:nBlocks
    i1 = (ib-1)*blockSize + 1;
    i2 = min(n, ib*blockSize);
    q = local_q_old_candidate_block(G(i1:i2,:), scorer.x, scorer.y, scorer.z, scorer.qScale);
    [dq, ~] = local_nearest_q(q, scorer.qRef, scorer.qMidEdges);
    hit = exp(-0.5 * (dq / cfg.lut.peakSigmaQ_Ainv).^2);
    s = hit * scorer.w;
    scores(i1:i2) = local_apply_tilt_prior(s, G(i1:i2,:), cfg);
    if progressEvery > 0 && (i2 >= nextReport || i2 == n)
        fprintf('  rescored  %6d / %6d, current best %.6f\n', i2, n, max(scores(1:i2)));
        nextReport = nextReport + progressEvery;
    end
end
end

% ======================================================================
function q = local_q_old_candidate_block(Gb, xRow, yRow, zRow, qScale)
% R=Ry(ty)*Rx(tx), with the measured per-pixel depth retained (all mm).
u = xRow - Gb(:,1); v = yRow - Gb(:,2); w = zRow;
z = Gb(:,3); tx = Gb(:,4); ty = Gb(:,5);
a = -sind(ty).*u + (cosd(ty).*sind(tx)).*v + ...
    (cosd(ty).*cosd(tx)).*w;
r2 = u.^2 + v.^2 + w.^2 + z.^2 + 2*z.*a;
cosAlpha = (z+a)./sqrt(max(r2, realmin('double')));
cosAlpha = max(min(cosAlpha,1),-1);
q = qScale.*sqrt(max(0,0.5*(1-cosAlpha)));
end

function q = local_q_old_candidate_block_gpu(Gb, scorer)
u = scorer.gx-Gb(:,1); v = scorer.gy-Gb(:,2); w = scorer.gz;
z = Gb(:,3); tx = Gb(:,4); ty = Gb(:,5);
a = -sind(ty).*u + (cosd(ty).*sind(tx)).*v + ...
    (cosd(ty).*cosd(tx)).*w;
r2 = u.^2+v.^2+w.^2+z.^2+2*z.*a;
cosAlpha = max(min((z+a)./sqrt(max(r2,eps('single'))),1),-1);
q = scorer.gQScale.*sqrt(max(0,0.5*(1-cosAlpha)));
end

function scores = local_apply_tilt_prior(scores, G, cfg)
scores = scores(:) - local_tilt_prior_penalty(G, cfg);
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
function tf = local_use_parallel_cpu(flag)
tf = false;
if islogical(flag)
    if ~flag || exist('gcp','file') ~= 2
        return
    end
    try
        if isempty(gcp('nocreate'))
            parpool('threads');
        end
        tf = true;
    catch
        tf = false;
    end
elseif ischar(flag) || isstring(flag)
    if strcmpi(flag, 'auto') && exist('gcp','file') == 2
        try
            tf = ~isempty(gcp('nocreate'));
        catch
            tf = false;
        end
    elseif strcmpi(flag, 'true') || strcmpi(flag, 'on')
        tf = local_use_parallel_cpu(true);
    end
end
end

% ======================================================================
function info = local_auto_select_device(info, Gsample, scorer, cfg)
if ~info.gpuAvailable || ~scorer.hasGPU || ~cfg.compute.autoBenchmark
    if info.gpuAvailable && scorer.hasGPU
        info.activeDevice = 'gpu';
    else
        info.activeDevice = 'cpu';
    end
    return
end

% Warm the GPU outside the timed region.
nWarm = min(128, size(Gsample,1));
local_score_candidate_matrix_gpu(Gsample(1:nWarm,:), scorer, cfg, 0);
gdev = gpuDevice;
wait(gdev);

t0 = tic;
local_score_candidate_matrix_cpu(Gsample, scorer, cfg, 0);
tCpu = toc(t0);

t0 = tic;
local_score_candidate_matrix_gpu(Gsample, scorer, cfg, 0);
wait(gdev);
tGpu = toc(t0);

info.benchmarkCPU_s = tCpu;
info.benchmarkGPU_s = tGpu;
if tGpu * cfg.compute.autoGpuMinSpeedup < tCpu
    info.activeDevice = 'gpu';
else
    info.activeDevice = 'cpu';
end
fprintf('Auto device benchmark on %d candidates: CPU %.3f s, GPU %.3f s -> %s.\n', ...
    size(Gsample,1), tCpu, tGpu, info.activeDevice);
end

% ======================================================================
function idxSelected = local_select_distinct_indices(P, orderedIdx, nWanted, scale, minDistance)
idxSelected = zeros(0,1);
scale = max(abs(scale(:).'), eps);
for j = 1:numel(orderedIdx)
    idx = orderedIdx(j);
    if isempty(idxSelected)
        idxSelected = idx;
    else
        d = sqrt(sum(((P(idx,:) - P(idxSelected,:)) ./ scale).^2, 2));
        if all(d >= minDistance)
            idxSelected(end+1,1) = idx;
        end
    end
    if numel(idxSelected) >= nWanted
        break
    end
end
if isempty(idxSelected) && ~isempty(orderedIdx)
    idxSelected = orderedIdx(1);
end
end

function fit = local_refine_from_lut(coarse, pts, ref, det, cfg)
Kmax = min(cfg.opt.topKToRefine, size(coarse.topP,1));
ordered = (1:size(coarse.topP,1)).';
[halfWidths, ~, ~, ~, ~] = local_lut_level_settings(cfg);
refineScale = halfWidths(end,:);
idxUse = local_select_distinct_indices(coarse.topP, ordered, Kmax, ...
    refineScale, cfg.opt.refineMinDistance);
K = numel(idxUse);

allP = nan(K,5);
allScore = -Inf(K,1);
allPeakScore = -Inf(K,1);
allPriorPenalty = Inf(K,1);
allAssign = cell(K,1);
allInfo = cell(K,1);

fprintf('\nRefining %d distinct exact-LUT candidates with robust q residuals.\n', K);
for k = 1:K
    p = coarse.topP(idxUse(k),:);
    infoCycles = cell(cfg.opt.reassignCycles,1);
    assignment = local_assign_points(p, pts, ref, cfg);

    for cyc = 1:cfg.opt.reassignCycles
        if nnz(assignment.keep) < cfg.assign.minAssignedPixels
            warning('Candidate %d cycle %d has only %d assigned pixels.', k, cyc, nnz(assignment.keep));
            break
        end

        pOld = p;
        qAssignedOld = assignment.qAssigned;
        resFcn = @(pp) local_old_residual_vector(pp, pts, assignment, det, cfg);
        [p, fval, info] = local_bounded_least_squares( ...
            resFcn, p, coarse.lb, coarse.ub, cfg.opt); %#ok<ASGLU>
        p = min(max(p, coarse.lb), coarse.ub);
        assignmentNew = local_assign_points(p, pts, ref, cfg);

        paramStep = max(abs((p-pOld) ./ max(coarse.ub-coarse.lb, eps)));
        assignmentSame = isequaln(assignmentNew.qAssigned, qAssignedOld);
        info.paramStepNormalized = paramStep;
        info.assignmentUnchanged = assignmentSame;
        infoCycles{cyc} = info;
        assignment = assignmentNew;

        if assignmentSame && paramStep < cfg.opt.reassignParamTol
            break
        end
    end

    [scoreBeforeWRMS, peakScore, priorPenalty] = ...
        local_peak_hit_score_exact(p, pts, ref, det, cfg);
    score = scoreBeforeWRMS - 0.15 * assignment.wrms_Ainv;
    allP(k,:) = p;
    allScore(k) = score;
    allPeakScore(k) = peakScore;
    allPriorPenalty(k) = priorPenalty;
    allAssign{k} = assignment;
    allInfo{k} = infoCycles;
    fprintf('  refine %2d score %.6f  peak %.6f  wrms %.5f  n %4d  p=[%+.3f %+.3f %+.3f  %+.3f %+.3f]\n', ...
        k, score, peakScore, assignment.wrms_Ainv, nnz(assignment.keep), p);
end

[~, ib] = max(allScore);
fit = struct();
fit.bestP = allP(ib,:);
fit.bestIndex = ib;
fit.bestScore = allScore(ib);
fit.bestPeakScore = allPeakScore(ib);
fit.bestPriorPenalty = allPriorPenalty(ib);
fit.bestAssignment = allAssign{ib};
fit.allP = allP;
fit.allScores = allScore;
fit.allPeakScores = allPeakScore;
fit.allPriorPenalties = allPriorPenalty;
fit.allAssignments = allAssign;
fit.allInfo = allInfo;
fit.coarseIndicesRefined = idxUse;
end

% ======================================================================
function assignment = local_assign_points(p, pts, ref, cfg)
q = local_q_old_points_fast(p, pts.x, pts.y, pts.z, ref.lambda_A);
[dq, idx] = local_nearest_q(q, ref.qPeaks_Ainv, ref.qMidEdges_Ainv);
keep = isfinite(q) & isfinite(dq) & dq <= cfg.assign.maxDQ_Ainv;

if nnz(keep) > cfg.assign.maxRefinePixels
    keepIdx = find(keep);
    take = keepIdx(unique(round(linspace(1,numel(keepIdx),cfg.assign.maxRefinePixels))));
    keep = false(size(keep));
    keep(take) = true;
end
qAssigned = nan(size(q));
qAssigned(keep) = ref.qPeaks_Ainv(idx(keep));
res = q(keep) - qAssigned(keep);
w = pts.w(keep);
if isempty(res)
    wrms = Inf;
else
    wrms = sqrt(sum(w(:) .* res(:).^2) / max(sum(w), eps));
end

assignment = struct();
assignment.qCalc = q;
assignment.dqNearest = dq;
assignment.idxNearest = idx;
assignment.keep = keep;
assignment.qAssigned = qAssigned;
assignment.wrms_Ainv = wrms;
assignment.nAssigned = nnz(keep);
assignment.usedPeakQ = unique(qAssigned(keep));
end

% ======================================================================
function r = local_old_residual_vector(p, pts, assignment, det, cfg)
id = assignment.keep;
q = local_q_old_points_fast(p, pts.x(id), pts.y(id), pts.z(id), ...
    12.398419843320026 / cfg.beam.EkeV);
res = q(:) - assignment.qAssigned(id);
w = double(pts.w(id));
w = w(:) / max(sum(w), eps);
r = sqrt(w) .* asinh(res / cfg.opt.robustScaleQ_Ainv);

priorPenalty = local_tilt_prior_penalty(p, cfg);
r(end+1,1) = sqrt(max(priorPenalty,0));
end

% ======================================================================
function [score, rawPeakScore, priorPenalty] = local_peak_hit_score_exact(p, pts, ref, det, cfg)
q = local_q_old_points_fast(p, pts.x, pts.y, pts.z, ref.lambda_A);
if any(~isfinite(q))
    score = -Inf;
    rawPeakScore = -Inf;
    priorPenalty = Inf;
    return
end
[dq, ~] = local_nearest_q(q, ref.qPeaks_Ainv, ref.qMidEdges_Ainv);
hit = exp(-0.5 * (dq / cfg.lut.peakSigmaQ_Ainv).^2);
w = pts.w(:);
rawPeakScore = sum(w .* hit(:)) / max(sum(w), eps);
priorPenalty = local_tilt_prior_penalty(p, cfg);
score = rawPeakScore - priorPenalty;
end

% ======================================================================
function q = local_q_old_points_fast(p, x, y, dz, lambda_A)
q = local_q_old_candidate_block(double(p(:).'), double(x(:).'), ...
    double(y(:).'), double(dz(:).'), 4*pi/lambda_A).';
end

function [lb, ub] = local_global_bounds(cfg)
lb = [cfg.bounds.beamX_mm(1), cfg.bounds.beamY_mm(1), cfg.bounds.zBeam_mm(1), ...
    cfg.bounds.thetaX_deg(1), cfg.bounds.thetaY_deg(1)];
ub = [cfg.bounds.beamX_mm(2), cfg.bounds.beamY_mm(2), cfg.bounds.zBeam_mm(2), ...
    cfg.bounds.thetaX_deg(2), cfg.bounds.thetaY_deg(2)];

% The main-axis prior guides the anchor grid and the soft score.  It changes
% the hard user bounds only when explicitly requested.
axisName = lower(char(cfg.prior.mainTiltAxis));
if ~any(strcmp(axisName, {'x','y','both'}))
    error('cfg.prior.mainTiltAxis must be x, y, or both.');
end
if cfg.prior.constrainBounds
    if strcmp(axisName, 'x')
        mag = cfg.prior.tiltDeg;
        if cfg.prior.tiltSign > 0
            lb(4) = max(lb(4), mag - 2*cfg.prior.tiltSigma_deg);
            ub(4) = min(ub(4), mag + 2*cfg.prior.tiltSigma_deg);
        elseif cfg.prior.tiltSign < 0
            lb(4) = max(lb(4), -mag - 2*cfg.prior.tiltSigma_deg);
            ub(4) = min(ub(4), -mag + 2*cfg.prior.tiltSigma_deg);
        end
    elseif strcmp(axisName, 'y')
        mag = cfg.prior.tiltDeg;
        if cfg.prior.tiltSign > 0
            lb(5) = max(lb(5), mag - 2*cfg.prior.tiltSigma_deg);
            ub(5) = min(ub(5), mag + 2*cfg.prior.tiltSigma_deg);
        elseif cfg.prior.tiltSign < 0
            lb(5) = max(lb(5), -mag - 2*cfg.prior.tiltSigma_deg);
            ub(5) = min(ub(5), -mag + 2*cfg.prior.tiltSigma_deg);
        end
    end
end
if any(lb >= ub)
    error('Invalid parameter bounds after applying prior. lb = [%s], ub = [%s]', num2str(lb), num2str(ub));
end
end

% ======================================================================

% ======================================================================
function G = local_prior_grid_candidates(lb, ub, cfg)
xVec = linspace(lb(1), ub(1), cfg.lut.priorGridXCount);
yVec = linspace(lb(2), ub(2), cfg.lut.priorGridYCount);
zVec = lb(3):cfg.lut.priorGridZStep_mm:ub(3);
if isempty(zVec) || abs(zVec(end)-ub(3)) > 10*eps
    zVec = unique([zVec ub(3)]);
end

axisName = lower(char(cfg.prior.mainTiltAxis));
main0 = cfg.prior.tiltSign * cfg.prior.tiltDeg;
mainOffsets = cfg.lut.priorMainTiltOffsets_deg;
minorOffsets = cfg.lut.priorMinorTiltOffsets_deg;
if strcmp(axisName, 'x')
    txVec = main0 + mainOffsets;
    tyVec = minorOffsets;
elseif strcmp(axisName, 'y')
    txVec = minorOffsets;
    tyVec = main0 + mainOffsets;
else
    txVec = lb(4):4:ub(4);
    tyVec = lb(5):4:ub(5);
end
if cfg.prior.tiltSign == 0
    if strcmp(axisName, 'x')
        txVec = unique([cfg.prior.tiltDeg + mainOffsets, -cfg.prior.tiltDeg + mainOffsets]);
    elseif strcmp(axisName, 'y')
        tyVec = unique([cfg.prior.tiltDeg + mainOffsets, -cfg.prior.tiltDeg + mainOffsets]);
    end
end

txVec = txVec(txVec >= lb(4) & txVec <= ub(4));
tyVec = tyVec(tyVec >= lb(5) & tyVec <= ub(5));
if isempty(txVec), txVec = (lb(4)+ub(4))/2; end
if isempty(tyVec), tyVec = (lb(5)+ub(5))/2; end
[X,Y,Z,TX,TY] = ndgrid(xVec, yVec, zVec, txVec, tyVec);
G = [X(:) Y(:) Z(:) TX(:) TY(:)];

if cfg.lut.includeBroadAnchorGrid
    xb = linspace(lb(1), ub(1), max(2,round(cfg.lut.broadAnchorXCount)));
    yb = linspace(lb(2), ub(2), max(2,round(cfg.lut.broadAnchorYCount)));
    zb = linspace(lb(3), ub(3), max(2,round(cfg.lut.broadAnchorZCount)));
    txb = local_anchor_vector(lb(4), ub(4), cfg.lut.broadAnchorTiltStep_deg);
    tyb = local_anchor_vector(lb(5), ub(5), cfg.lut.broadAnchorTiltStep_deg);
    [Xb,Yb,Zb,TXb,TYb] = ndgrid(xb,yb,zb,txb,tyb);
    G = [G; Xb(:) Yb(:) Zb(:) TXb(:) TYb(:)];
end

G = min(max(G, lb), ub);
G = unique(round(G*1e8)/1e8, 'rows');
end

% ======================================================================
function v = local_anchor_vector(lo, hi, step)
step = max(abs(step), eps);
v = lo:step:hi;
v = unique([lo, v, hi, 0]);
v = v(v >= lo & v <= hi);
if isempty(v)
    v = 0.5*(lo+hi);
end
end

% ======================================================================
function G = local_candidate_cloud(lb, ub, n, skipOffset)
D = numel(lb);
if n <= 0
    G = zeros(0,D);
    return
end
if nargin < 4
    skipOffset = 0;
end
if exist('sobolset','file') == 2
    try
        s = sobolset(D, 'Skip', 1024 + skipOffset, 'Leap', 97);
        s = scramble(s, 'MatousekAffineOwen');
        U = net(s, n);
    catch
        U = rand(n, D);
    end
else
    U = rand(n, D);
end
G = lb + U .* (ub - lb);
end

% ======================================================================
function [dmin, idx] = local_nearest_q(q, qRef, midEdges)
% Exact nearest neighbor for a sorted one-dimensional peak list.
qRef = qRef(:);
if nargin < 3 || isempty(midEdges)
    midEdges = [-Inf; 0.5*(qRef(1:end-1) + qRef(2:end)); Inf];
end
idx = bin_index(q, midEdges);
qNearest = qRef(idx(:));
qNearest = reshape(qNearest, size(q));
dmin = abs(q - qNearest);
end

% ======================================================================
function y = local_gaussian_fwhm(x, x0, fwhm)
sigma = fwhm / (2*sqrt(2*log(2)));
y = exp(-0.5*((x(:)-x0)/sigma).^2);
end

% ======================================================================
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
function info = local_resolve_compute(opts)
requested = lower(char(opts.device));
if ~ismember(requested, {'auto','cpu','gpu'})
    error('cfg.compute.device must be auto, cpu, or gpu.');
end

gpuAvailable = false;
gpuName = '';
try
    if exist('canUseGPU','file') == 2
        gpuAvailable = canUseGPU;
    elseif exist('gpuDeviceCount','file') == 2
        gpuAvailable = gpuDeviceCount("available") > 0;
    end
    if gpuAvailable
        if opts.resetGPU
            reset(gpuDevice);
        end
        gd = gpuDevice;
        gpuName = gd.Name;
    end
catch
    gpuAvailable = false;
    gpuName = '';
end

if strcmp(requested, 'gpu') && ~gpuAvailable
    if opts.gpuRequired
        error('GPU was requested but no usable MATLAB GPU was found.');
    end
    warning('GPU was requested but unavailable; using CPU.');
    active = 'cpu';
elseif strcmp(requested, 'gpu')
    active = 'gpu';
elseif strcmp(requested, 'cpu')
    active = 'cpu';
elseif gpuAvailable
    active = 'auto';
else
    active = 'cpu';
end

info = struct();
info.requestedDevice = requested;
info.activeDevice = active;
info.gpuAvailable = gpuAvailable;
info.gpuName = gpuName;
info.benchmarkCPU_s = NaN;
info.benchmarkGPU_s = NaN;
end

% ======================================================================
function cfg = local_merge_struct(cfg, user)
if isempty(user)
    return
end
names = fieldnames(user);
for i = 1:numel(names)
    k = names{i};
    if isstruct(user.(k)) && isfield(cfg, k) && isstruct(cfg.(k))
        cfg.(k) = local_merge_struct(cfg.(k), user.(k));
    else
        cfg.(k) = user.(k);
    end
end
end

% ======================================================================
function p = local_prctile(x, pct)
x = x(isfinite(x));
if isempty(x)
    p = NaN;
    return
end
try
    p = prctile(x, pct);
catch
    x = sort(x(:));
    idx = 1 + (numel(x)-1) * pct/100;
    lo = floor(idx); hi = ceil(idx);
    if lo == hi
        p = x(lo);
    else
        p = x(lo) + (idx-lo) * (x(hi)-x(lo));
    end
end
end

% ======================================================================

function idx=bin_index(q,edges)
if exist('OCTAVE_VERSION','builtin')
    [~,idx]=histc(q,edges);
    idx(idx==numel(edges))=numel(edges)-1;
else
    idx=discretize(q,edges);
end
end
