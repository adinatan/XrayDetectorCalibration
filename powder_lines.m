function [q,I]=powder_lines(c,limit)
% Nominal cubic lattice spacings for line-position fits. Override with lot values.
r=c.ref;
switch c.reference
    case 'peaks'
        [q,I]=read_reference(r);
        return
    case 'agbeh'
        spacing=58.38;
        if ~isempty(r.lattice_A), spacing=r.lattice_A;end
        q=2*pi*r.orders(:)/spacing; I=ones(size(q)); return
    case 'si', lattice=5.4312;
    case 'ceo2', lattice=5.411651;
    case 'lab6_660c', lattice=4.156826;
    otherwise, error('Unknown powder standard.');
end
if ~isempty(r.lattice_A), lattice=r.lattice_A; end
assert(isscalar(lattice)&&lattice>0&&lattice<100);
n=ceil(limit*lattice/(2*pi));
s=[];
for h=0:n
    for k=0:h
        l=(0:k).';
        ok=true(size(l));
        if ~strcmp(c.reference,'lab6_660c')
            ok=mod(h-k,2)==0 & mod(k-l,2)==0;
        end
        if strcmp(c.reference,'si')
            ok=ok & (mod(h,2)==1 | mod(h+k+l,4)==0);
        end
        s=[s; h^2+k^2+l(ok).^2]; 
    end
end
q=2*pi*sqrt(unique(s(s>0)))/lattice;
I=ones(size(q));
end
