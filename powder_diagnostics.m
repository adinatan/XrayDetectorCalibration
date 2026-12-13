function out=powder_diagnostics(out)
% Summarize assigned ring pixels. Preserve all rejected points in the raw fit.
a=out.fit.bestAssignment;
keep=a.keep & isfinite(a.qAssigned) & isfinite(a.qCalc);
q=out.reference.qPeaks_Ainv(:);
n=numel(q);
count=zeros(n,1); med=nan(n,1); lo=med; hi=med;
for j=1:n
    use=keep & a.idxNearest==j;
    v=sort(a.qCalc(use)-q(j));
    count(j)=numel(v);
    if ~isempty(v)
        med(j)=median(v);
        lo(j)=v(1+round(.16*(numel(v)-1)));
        hi(j)=v(1+round(.84*(numel(v)-1)));
    end
end
out.rings=struct('q',q,'counts',count,'medianDQ',med,'p16',lo,'p84',hi, ...
    'rejected',nnz(~keep),'assigned',nnz(keep));
v=out.validation;
v.supportedFirstSix=nnz(count(1:min(6,n))>=10);
if isfield(out.cfg.powder.validation,'checkFirstSix') && out.cfg.powder.validation.checkFirstSix
    if v.supportedFirstSix<6
        v.accepted=false;
        v.messages{end+1}='Missing low-order powder lines. Verify distance, energy and indexing.';
        warning('%s',v.messages{end});
    end
end
out.validation=v;
fprintf('Assigned %d of %d candidates. First six reference lines with >=10 pixels: %d.\n',nnz(keep),numel(keep),v.supportedFirstSix);
end
