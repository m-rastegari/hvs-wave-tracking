function [signal_filt,bInd] = tointerpolate(signal,bInd,method)

%assert(length(size(signal)) == 2 & size(signal,2) > size(signal,1),'Input dimensions are wrong!')

if length(size(signal)) == 2

    if size(signal,2) < size(signal,1)
        signal = signal';
    end

elseif length(size(signal)) == 3

    assert(size(signal,3) > size(signal,1) & size(signal,3) > size(signal,2),'Check input dimensions')
    signal = reshape(signal,256,[]);
    
end

Coord(:,2) = reshape(repmat([1:16],16,1),[],1);
Coord(:,1) = repmat([1:16]',16,1);
%mesh grid for 2d interpolation
[bY, bX] = meshgrid([1:16]',[1:16]');

if strcmp(method,'frame') && isempty(bInd)
    mu = mean(signal,1);
    sigma = std(signal,0,1);

    LB = mu - 3*sigma;
    HB = mu + 3*sigma;

    bInd = signal <= LB | signal >= HB;
    
end

gInd = ~bInd;
map = nan(256,1);

signal_filt = zeros(16,16,size(signal,2));

for k = 1:size(signal,2)
    if strcmp(method,'frame')
        goodCh = find(gInd(:,k));
    else
        goodCh = find(gInd); 
    end
    map(goodCh) = signal(goodCh,k);
    F = scatteredInterpolant(Coord(goodCh,1),Coord(goodCh,2),map(goodCh),'natural'); %interpolates bad channels
    signal_filt(:,:,k) = F(bX,bY);
end

end