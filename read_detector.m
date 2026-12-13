function [I,pix,valid,group,c]=read_detector(file,c)
% Load one calibrated mean. Coordinate maps use um. Regular frames use row/column.
d=detector_layout(c.detector);
f=c.fields;
if isstruct(file)
    S=file;
else
    vars=whos('-file',file);
    fields=intersect(struct2cell(f),{vars.name});
    assert(~isempty(fields),'Check cfg.fields against whos -file.');
    S=load(file,fields{:});
end
assert(isfield(S,f.image),'Missing image field %s. Set cfg.fields.image.',f.image);
I=double(S.(f.image));
valid=isfinite(I);
if strncmp(d.name,'pilatus',7), valid=valid & I~=-1 & I~=-2; end
sz=[size(I,1) size(I,2) size(I,3)];
assert(ndims(I)<=3 && min(sz(1:2))>1 && isreal(I),'Supply one image, with module last.');
if ~isempty(f.empty)
    assert(isequal(size(S.(f.empty)),size(I)),'Empty frame shape mismatch.');
    I=I-c.emptyScale*double(S.(f.empty));
end
if isempty(c.beam.EkeV)
    assert(isfield(S,f.energy),'Supply cfg.beam.EkeV or photon_energy in eV.');
    en=double(S.(f.energy));
    en=sort(en(isfinite(en)&en>0));
    cut=floor(numel(en)*c.beam.energyTrimPct/200);
    assert(cut>=0 && 2*cut<numel(en),'Invalid energy trim or missing energies.');
    c.beam.EkeV=(mean(en(1+cut:end-cut))-c.beam.energyOffset_eV)/1000;
end
assert(isscalar(c.beam.EkeV)&&isfinite(c.beam.EkeV)&&c.beam.EkeV>0&&c.beam.EkeV<200,'Energy in keV required.');
valid=valid & isfinite(I);
if isfield(S,f.mask)
    m=S.(f.mask);
    assert(isequal(size(m),size(I)),'Mask size mismatch.');
    valid=valid & isfinite(m) & m>0;
elseif d.mapped
    error('Surveyed detector requires an explicit positive-good mask.');
end
if ~isempty(d.shape) && ~isequal(d.shape,sz)
    assert(d.mapped && isequal(d.shape([2 1 3]),sz),'Expected %s, found %s. Check detector and axes.',mat2str(d.shape),mat2str(sz));
    d.chip=fliplr(d.chip);
end
if d.mapped
    x=S.(f.x); y=S.(f.y); z=S.(f.z);
    assert(isequal(size(I),size(x),size(y),size(z)),'XYZ and image shapes must match.');
    if isempty(c.geometry.zReference_um), c.geometry.zReference_um=mean(double(z(isfinite(z)))); end
    pix=detector_pixels(x,y,z,c.geometry);
    valid=valid & reshape(all(isfinite(pix),2)&pix(:,7)>0,sz);
    pitch=sqrt(median(pix(valid(:),7)))*1000;
    if isempty(c.pitch_um), c.pitch_um=pitch; end
    assert(abs(pitch/c.pitch_um-1)<.15,'Check coordinate units and module ordering.');
    group=repmat(reshape(uint16(1:sz(3)),1,1,[]),sz(1),sz(2),1);
    for dim=1:2
        edge=c.mask.edgePixels; seam=c.mask.seamPixels;
        bad=[1:edge sz(dim)-edge+1:sz(dim)];
        if ~isempty(d.chip)
            for b=d.chip(dim):d.chip(dim):sz(dim)-1
                bad=[bad b-seam+1:b+seam]; 
            end
        end
        if dim==1,valid(bad,:,:)=false;else,valid(:,bad,:)=false;end
    end
else
    assert(sz(3)==1 && isscalar(c.pitch_um) && isfinite(c.pitch_um) && c.pitch_um>0,'Flat images require the effective pitch in um.');
    c.geometry.zReference_um=0;
    pitch=c.pitch_um/1000;
    [x,y]=meshgrid(1:sz(2),1:sz(1));
    pix=zeros(numel(I),7);
    pix(:,1)=x(:)*pitch; pix(:,2)=y(:)*pitch;
    pix(:,6)=1; pix(:,7)=pitch^2;
    if isempty(d.module)
        group=ones(sz,'uint16');
    else
        step=d.module+d.gap;
        row=mod(y-1,step(1)); col=mod(x-1,step(2));
        valid=valid & row<d.module(1) & col<d.module(2);
        if c.cdte
            if d.pitch==172
                valid=valid & abs(col-243)>1;
            elseif d.pitch==75 && d.module(2)==1028 && sz(2)>=1028
                valid=valid & col~=513 & col~=514;
            else
                error('Supply an explicit sensor mask for this CdTe variant and set cdte=false.');
            end
        end
        group=uint16(1+floor((y-1)/step(1))*ceil(sz(2)/step(2))+floor((x-1)/step(2)));
    end
    e=c.mask.edgePixels;
    valid([1:e end-e+1:end],:)=false; valid(:,[1:e end-e+1:end])=false;
end
for a=c.mask.rectangles.'
    assert(numel(a)==5 && all(a==fix(a)) && all(a>=1) && a(1)<=sz(3) && a(2)<=a(3) && a(3)<=sz(1) && a(4)<=a(5) && a(5)<=sz(2),'Invalid rectangle.');
    valid(a(2):a(3),a(4):a(5),a(1))=false;
end
if c.mask.minRadius_mm>0
    valid=valid & reshape(hypot(pix(:,1)-c.initialP(1),pix(:,2)-c.initialP(2))>=c.mask.minRadius_mm,sz);
end
assert(nnz(valid)>100,'Insufficient usable pixels.');
end
