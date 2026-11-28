function padj = fdrBH(p)
% benjamini-hochberg adjusted p values, NaN stays NaN
padj = nan(size(p));
ok = isfinite(p);
[ps, idx] = sort(p(ok));
ps = ps(:);
m = numel(ps);
q = ps .* m ./ (1:m)';
for i = m-1:-1:1
    q(i) = min(q(i), q(i+1));
end
tmp = nan(m, 1);
tmp(idx) = min(q, 1);
padj(ok) = tmp;
end
