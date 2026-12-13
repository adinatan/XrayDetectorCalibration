function [q,I,sigma]=read_reference(r)
% First two columns are q in inverse Angstrom and intensity. Third is optional sigma.
if isempty(r.file)
    q=r.q(:); I=r.I(:); sigma=r.sigma(:);
else
    [~,~,ext]=fileparts(r.file);
    if strcmpi(ext,'.mat')
        S=load(r.file); q=S.q(:); I=S.I(:); sigma=[];
        if isfield(S,'sigma'), sigma=S.sigma(:); end
    else
        a=load(r.file,'-ascii');
        assert(size(a,2)==2 || size(a,2)==3,'Use numeric q,I[,sigma] columns without a header.');
        q=a(:,1); I=a(:,2); sigma=[];
        if size(a,2)==3, sigma=a(:,3); end
    end
end
q=double(q); I=double(I); sigma=double(sigma);
assert(numel(q)>=2 && numel(q)==numel(I) && all(isfinite([q;I])) && all(diff(q)>0) && q(1)>=0,'Provide increasing nonnegative q and finite I.');
assert(isempty(sigma) || (numel(sigma)==numel(q) && all(isfinite(sigma)&sigma>0)),'Invalid reference sigma.');
end
