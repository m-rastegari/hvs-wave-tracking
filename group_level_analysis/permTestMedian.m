function p = permTestMedian(yA, yB, nPerm, maxN, tail)
% permutation test on the difference of the medians, median(yB) - median(yA)
%
%   p = permTestMedian(yA, yB, nPerm, maxN, tail)
%
%   tail : 'two-sided', 'greater' (median(yB) > median(yA)) or 'less'
%   maxN : if both groups together are bigger, each group is subsampled (keeping their
%          proportions) to save time
% the group labels of the pooled values are shuffled nPerm times.

yA = yA(:);  yB = yB(:);
nA = numel(yA);  nB = numel(yB);
if nA == 0 || nB == 0, p = NaN; return; end
if nA + nB > maxN
    nA2 = max(1, round(maxN * nA / (nA + nB)));
    nB2 = max(1, maxN - nA2);
    if nA2 > nA, nA2 = nA;  nB2 = min(nB, maxN - nA2); end
    if nB2 > nB, nB2 = nB;  nA2 = min(nA, maxN - nB2); end
    yA = yA(randperm(nA, nA2));
    yB = yB(randperm(nB, nB2));
    nA = nA2;
end

obs = median(yB) - median(yA);
Y = [yA; yB];
extreme = 0;
for b = 1:nPerm
    idx  = randperm(numel(Y));
    stat = median(Y(idx(nA+1:end))) - median(Y(idx(1:nA)));
    switch tail
        case 'two-sided', extreme = extreme + (abs(stat) >= abs(obs));
        case 'greater',   extreme = extreme + (stat >= obs);
        case 'less',      extreme = extreme + (stat <= obs);
    end
end
p = (extreme + 1) / (nPerm + 1);
end
