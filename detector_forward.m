function [A,g]=detector_forward(pix,p,cfg,lut)
% Each row of A is the depth-integrated response to the reference intensity
% and smooth nuisance terms. Empty LUT requests geometry only.
cx=cosd(p(4)); sx=sind(p(4)); cy=cosd(p(5)); sy=sind(p(5));
R=[cy sy*sx sy*cx; 0 cx -sx; -sy cy*sx cy*cx];
xyz=(pix(:,1:3)-[p(1:2) 0])*R.'+[0 0 p(3)];
normal=pix(:,4:6)*R.';
X=xyz(:,1); Y=xyz(:,2); Z=xyz(:,3);
rho2=X.^2+Y.^2;
f=cfg.geometry.polFractionY;
polTerm=(1-f)*X.^2+f*Y.^2;
proj=normal(:,1).*X+normal(:,2).*Y;
scale=4*pi*cfg.beam.EkeV/12.398419843320026;
% Five-point Gauss-Legendre average over a uniform gas column.
nodes=[0 -.5384693101056831 .5384693101056831 -.906179845938664 .906179845938664];
weights=[.568888888888889 .478628670499366 .478628670499366 .236926885056189 .236926885056189]/2;
if cfg.cellLength_mm==0
    nodes=0; weights=1;
end
A=[];
if ~isempty(lut)
    A=zeros(numel(X),cfg.backgroundOrder+2);
end
if nargout>1
    omegaSum=zeros(size(X)); responseSum=omegaSum;
    shift=omegaSum; second=omegaSum;
end
for k=1:numel(nodes)
    z=Z-nodes(k)*cfg.cellLength_mm/2;
    r2=rho2+z.^2;
    q=scale*sin(0.5*atan2(sqrt(rho2),z));
    omega=pix(:,7).*abs(proj+normal(:,3).*z)./(r2.*sqrt(r2));
    response=weights(k)*omega.*(1-polTerm./r2);
    if ~isempty(lut)
        if isfield(lut,'table')
            intensity=interp1(lut.table(:,1),lut.table(:,2),q,'linear',NaN);
            assert(all(isfinite(intensity)),'Tabulated q domain exceeded. Extend reference or tighten bounds.');
        else
            h=q/lut.step;
            j=floor(h)+1;
            intensity=lut.I(j)+(h-j+1).*(lut.I(j+1)-lut.I(j));
        end
        A(:,1)=A(:,1)+response.*intensity;
        term=response;
        for b=0:cfg.backgroundOrder
            A(:,b+2)=A(:,b+2)+term;
            term=term.*((q-3)/3);
        end
    end
    if nargout>1
        if k==1
            g.qMap=q; g.rayLength_mm=sqrt(r2);
            g.phiMap=atan2(Y,X);
            g.phiDisplayMap=atan2(X,Y);
            g.twoThetaMap_deg=atan2d(sqrt(rho2),z);
            g.forwardMask=Z>cfg.cellLength_mm/2 & isfinite(q);
        end
        omegaSum=omegaSum+weights(k)*omega;
        responseSum=responseSum+response;
        shift=shift+response.*(q-g.qMap);
        second=second+response.*(q-g.qMap).^2;
    end
end
if nargout>1
    g.qMeanMap=g.qMap+shift./responseSum;
    g.qSigmaMap=sqrt(max(0,second./responseSum-(shift./responseSum).^2));
    g.geometryCorr=(cfg.pitch_um/1000/p(3))^2./omegaSum;
    g.polarizationCorr=omegaSum./responseSum;
    g.totalCorr=g.geometryCorr.*g.polarizationCorr;
    g.totalCorr(~g.forwardMask | ~isfinite(g.totalCorr))=NaN;
end
end
