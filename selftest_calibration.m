function selftest_calibration()
% Test every layout definition and two independent synthetic calibration paths.
names=detector_layout();
for j=1:numel(names)
    d=detector_layout(names{j});
    if ~isempty(d.shape), assert(numel(d.shape)==3 && all(d.shape>0) && d.pitch>0); end
end
fprintf('Checked %d detector definitions.\n',numel(names));
q=(0:.01:7)';
for key={'sf6','xe','kr','ar','ne','he','n2','o2','i2','co2'}
    c=fixture(key{1});
    y=intensity_reference(q,c);
    assert(all(isfinite(y)) && all(y>0));
end
c=fixture('molecule');
c.ref.atoms={'C','O','O'}; c.ref.xyz_A=[0 0 0;1.162 0 0;-1.162 0 0];
assert(max(abs(intensity_reference(q,c)-y))<1e-9);
for key={'si','ceo2','lab6_660c','agbeh'}
    c=fixture(key{1});
    [peaks,~]=powder_lines(c,9);
    assert(numel(peaks)>=4 && all(diff(peaks)>0));
end
for key={'xe','tabulated'}
    c=fixture(key{1});
    c.pitch_um=172; c.beam.EkeV=10;
    c.initialP=[20 16 32 0 0];
    c.halfWidth=[2 2 5 3 3];
    c.output.makePlots=false;
    c.diagnostics.computeUncertainty=false;
    c.nCoarse=500; c.nFit=3500;
    truth=[21 15.4 33.3 .7 -.9];
    [X,Y]=meshgrid(1:240,1:190);
    a=truth(4)*pi/180; b=truth(5)*pi/180;
    R=[cos(b) 0 sin(b);0 1 0;-sin(b) 0 cos(b)]*[1 0 0;0 cos(a) -sin(a);0 sin(a) cos(a)];
    ray=[X(:)*.172-truth(1) Y(:)*.172-truth(2) zeros(numel(X),1)]*R.'+[0 0 truth(3)];
    r=sqrt(sum(ray.^2,2));
    q0=4*pi*10/12.398419843320026*sin(.5*acos(ray(:,3)./r));
    if strcmp(c.reference,'tabulated')
        c.ref.file=fullfile(fileparts(mfilename('fullpath')),'sf6_table.csv');
        [grid,curve]=read_reference(c.ref);
        c.ref.file=''; c.ref.q=grid; c.ref.I=curve; c.ref.sigma=ones(size(grid));
    end
    y=intensity_reference(q0,c).*abs(ray*R(:,3))./r.^3.*(1-(ray(:,1)./r).^2);
    data.image=reshape(y,size(X));
    out=detector_calibration(data,c);
    assert(max(abs(out.params-truth))<.003 && sum(out.TP.counts(:))==numel(X));
end
fprintf('PASS: reference checks and Xe / tabulated pose recovery.\n');
end

function c=fixture(reference)
% Synthetic flat detector only. No experimental defaults are accessed.
c.detector='flat'; c.reference=reference;
c.fields=struct('image','image','mask','mask','empty','');
c.geometry=struct('depthSign',-1,'polFractionY',0,'zReference_um',0);
c.mask=struct('edgePixels',0,'rectangles',zeros(0,5),'minRadius_mm',0);
c.ref=struct('fp',0,'fpp',0,'file','','rSF_A',1.561,'rms_A',[.044 .061 .056], ...
    'lattice_A',[],'orders',1:10,'pairRMS_A',[]);
c.blockSize=1; c.backgroundOrder=-1; c.cellLength_mm=0; c.qRange=[0 Inf];
c.output=struct('runQPhi',true,'dq',.01,'nPhi',360,'saveMat',false);
end
