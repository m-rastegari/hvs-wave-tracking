function Ind = Sub2Ind(Siz, Sub)
% subscripts (one row per point) to linear indices
%   Ind = Sub2Ind(Siz, Sub), Sub is nPoints x numel(Siz)
% no range check, out-of-range rows give out-of-range indices

CumProd = [1, cumprod(Siz(1:end-1))];
Ind     = (Sub - 1) * CumProd(:) + 1;
end
