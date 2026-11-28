function Sub = Ind2Sub(Siz, Ind)
% linear indices to subscripts, one row per index
%   Sub = Ind2Sub(Siz, Ind) gives a numel(Ind) x numel(Siz) matrix
% same as ind2sub, but all dimensions come back in one matrix

nDims   = numel(Siz);
Ind     = Ind(:) - 1;
Sub     = zeros(numel(Ind), nDims);
CumProd = [1, cumprod(Siz(1:end-1))];
for d = nDims:-1:1
    Sub(:, d) = floor(Ind / CumProd(d)) + 1;
    Ind       = rem(Ind, CumProd(d));
end
end
