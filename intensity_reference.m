function I=intensity_reference(q,c)
% Isotropic elastic independent-atom intensity. q in inverse Angstrom.
r=c.ref;
switch lower(c.reference)
    case 'tabulated'
        [grid,y]=read_reference(r);
        I=interp1(grid,y,q,'linear',NaN);
        return
    case {'xe','ar','kr','ne','he'}
        species=[upper(c.reference(1)) lower(c.reference(2:end))];
        I=abs(atom(q,species)+r.fp+1i*r.fpp).^2;
        return
    case 'sf6'
        S=atom(q,'S'); F=atom(q,'F');
        d=r.rSF_A*[1 sqrt(2) 2];
        I=S.^2+6*F.^2+12*S.*F.*pair(q,d(1),r.rms_A(1)) ...
            +24*F.^2.*pair(q,d(2),r.rms_A(2))+6*F.^2.*pair(q,d(3),r.rms_A(3));
        return
    case 'n2', symbols={'N','N'}; pos=[0 1.098];
    case 'o2', symbols={'O','O'}; pos=[0 1.2075];
    case 'i2', symbols={'I','I'}; pos=[0 2.6663];
    case 'co2', symbols={'O','C','O'}; pos=[-1.162 0 1.162];
    case 'molecule'
        symbols=r.atoms;
        assert(iscell(symbols)&&~isempty(symbols)&&isequal(size(r.xyz_A),[numel(symbols) 3])&&all(isfinite(r.xyz_A(:))),'Use atoms and N-by-3 Cartesian xyz_A.');
    otherwise, error('Unknown intensity reference %s.',c.reference);
end
n=numel(symbols);
if strcmp(c.reference,'molecule'), xyz=r.xyz_A;else, xyz=pos(:);end
width=r.pairRMS_A;
if isempty(width), width=0; end
if isscalar(width), width=repmat(width,n,n); end
assert(isequal(size(width),[n n]) && all(width(:)>=0) && all(isfinite(width(:))),'Supply scalar or N-by-N pair RMS.');
I=zeros(size(q));
f=cell(n,1);
for j=1:n
    f{j}=atom(q,symbols{j});
    I=I+f{j}.^2;
    for k=1:j-1
        I=I+2*f{j}.*f{k}.*pair(q,norm(xyz(j,:)-xyz(k,:)),width(k,j));
    end
end
end

function f=atom(q,name)
b=CMcoef_cif(name);
f=b(6);
s=(q/(4*pi)).^2;
for j=1:5
    f=f+b(j)*exp(-b(j+6)*s);
end
end

function v=pair(q,d,u)
x=q*d;
v=ones(size(x));
use=x~=0;
v(use)=sin(x(use))./x(use);
v=v.*exp(-.5*(q*u).^2);
end
