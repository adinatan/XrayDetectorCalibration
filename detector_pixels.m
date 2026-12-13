function pix=detector_pixels(x,y,z,opts)
% Input surveyed coordinates in um. Output columns in mm, area in mm^2.
assert(isequal(size(x),size(y),size(z)) && ndims(x)<=3);
x=double(x)/1000;
y=double(y)/1000;
z=opts.depthSign*(double(z)-opts.zReference_um)/1000;
pix=zeros(numel(x),7);
for t=1:size(x,3)
    [xc,xr]=gradient(x(:,:,t));
    [yc,yr]=gradient(y(:,:,t));
    [zc,zr]=gradient(z(:,:,t));
    normal=[yr(:).*zc(:)-zr(:).*yc(:), zr(:).*xc(:)-xr(:).*zc(:), ...
        xr(:).*yc(:)-yr(:).*xc(:)];
    area=sqrt(sum(normal.^2,2));
    i=(t-1)*numel(area)+(1:numel(area));
    pix(i,:)=[reshape(x(:,:,t),[],1),reshape(y(:,:,t),[],1), ...
        reshape(z(:,:,t),[],1),normal./area,area];
end
end
