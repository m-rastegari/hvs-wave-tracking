function bInd = get_bad_channels(signal,numCh,nbrh_sz,binsz,plt_flag)

%add DefaultArgs
%annotate

if isempty(numCh)
    numCh = 256;
end
if isempty(nbrh_sz)
    nbrh_sz = 3;
end
if isempty(binsz)
    binsz = round(.02*length(signal));
end
if isempty(plt_flag)
    plt_flag = 0;
end

badch_diags = bad_channel_descriptors(signal, numCh, nbrh_sz, binsz,plt_flag);

H = median(badch_diags{9},2);

O = zeros(256,9);
for i = 1:9
    if i ~= 9
        delta = std(badch_diags{i});
        O(:,i) = abs(badch_diags{i} - median(badch_diags{i}))/delta;
    else
        delta = std(H);
        O(:,i) = abs(H - mean(H))/delta; %weighted by distance from the median
    end
end

thr =round(.6*max(nansum(O,2))); 
bInd = nansum(O,2) >= thr;

end
