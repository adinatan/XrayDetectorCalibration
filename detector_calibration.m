function out=detector_calibration(file,c)
% DETECTOR_CALIBRATION Fit one mean detector exposure to a standard.
% START_HERE.m supplies the full configuration.
state=rng; cleanup=onCleanup(@()rng(state)); rng(11);
c.reference=lower(char(c.reference));
powder=ismember(c.reference,{'lab6','lab6_660c','ceo2','si','agbeh','cif','peaks'});
p=c.initialP; w=c.halfWidth;
assert(isequal(size(p),[1 5]) && isequal(size(w),[1 5]) && all(isfinite([p w])) && all(w>0),'Expected five pose parameters and positive half-widths.');
assert(isscalar(c.cellLength_mm) && c.cellLength_mm>=0 && p(3)-w(3)>c.cellLength_mm/2,'Check source length and distance bounds.');
assert(ismember(c.geometry.depthSign,[-1 1]) && c.geometry.polFractionY>=0 && c.geometry.polFractionY<=1);
assert(ismember(c.backgroundOrder,-1:3) && numel(c.qRange)==2 && c.qRange(1)>=0 && c.qRange(2)>c.qRange(1));
[I,pix,mask,group,c]=read_detector(file,c);
sz=size(I);
if powder
    assert(c.cellLength_mm==0,'Peak mode assumes a thin powder. Use a tabulated intensity for depth integration.');
    out=powder_fit(I,pix,mask,group,c);
    out.input.nFit=numel(out.scorePoints.x);
    out.mode='peaks';
else
    if ismember(c.reference,{'xe','ar','kr','ne','he'})
        warning('Monatomic intensity has no molecular fringes. Check distance against a second standard and inspect the fit sensitivity.');
    end
    [out,mask]=intensity_fit(I,pix,mask,group,c);
    out.mode='intensity';
end
p=out.params;
out.params_columns={'beamX_mm','beamY_mm','zBeam_mm','thetaX_deg','thetaY_deg'};
out.legacy_xyz_um=[p(3) p(1) p(2)]*1000;
out.cfg=c;
if powder, out=powder_diagnostics(out); end
out.input.shape=sz;
out.input.zReference_um=c.geometry.zReference_um;
out.input.energy_keV=c.beam.EkeV;
layout=detector_layout(c.detector);
if ~layout.mapped, out.beamXY_px=p(1:2)*1000/c.pitch_um; end
for first=1:131072:numel(I)
    ii=first:min(numel(I),first+131071);
    [~,g]=detector_forward(pix(ii,:),p,c,[]);
    names=fieldnames(g);
    for k=1:numel(names)
        name=names{k};
        if first==1, out.geom.(name)=zeros(sz,class(g.(name))); end
        out.geom.(name)(ii)=g.(name);
    end
end
out.geom.params=p; out.geom.EkeV=c.beam.EkeV;
out.geom.zReference_um=c.geometry.zReference_um;
out.mask=mask & isfinite(out.geom.totalCorr);
assert(any(out.mask(:)),'No usable forward pixels.');
out.TP=[];
if c.output.runQPhi
    q=out.geom.qMap(out.mask);
    phi=out.geom.phiMap(out.mask);
    value=I(out.mask).*out.geom.totalCorr(out.mask);
    dq=c.output.dq; np=c.output.nPhi;
    nq=floor(max(q)/dq)+1;
    bins=[1+floor(q(:)/dq),min(np,1+floor((phi(:)+pi)*np/(2*pi)))];
    T.counts=accumarray(bins,1,[nq np]);
    T.sum=accumarray(bins,value(:),[nq np]);
    T.mean=T.sum./T.counts;
    T.qCenters=((1:nq)'-.5)*dq; T.phiCenters=((1:np)-.5)*2*pi/np-pi;
    out.TP=T;
    out.profile.qCenters=T.qCenters;
    out.profile.counts=sum(T.counts,2);
    out.profile.mean=sum(T.sum,2)./out.profile.counts;
end
fprintf('\n%s / %s   %.7f keV\n',c.detector,c.reference,c.beam.EkeV);
disp('X (mm)     Y (mm)     distance (mm)     tilt X (deg)     tilt Y (deg)');
fprintf('%11.5f %11.5f %13.5f %15.5f %15.5f\n',p);
if ~isempty(out.uncertainty)
    fprintf('Conditional SE using %s\n',out.blocks);
    disp(out.uncertainty.jackknifeSE);
    if isfield(out.uncertainty,'reliable') && ~out.uncertainty.reliable
        warning('Provisional uncertainty. %s',strjoin(out.uncertainty.messages,' / '));
    end
end
if c.output.makePlots, plot_calibration(out); end
if c.output.saveMat
    if exist('OCTAVE_VERSION','builtin')
        save('-mat7-binary',c.output.matFile,'out');
    else
        save(c.output.matFile,'out','-v7.3');
    end
end
end
