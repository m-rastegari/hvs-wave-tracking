function badch_diags = bad_channel_descriptors(sig, numCh, nbrs, binsz,plot_flag)

% References:
% [1] Tuyisenge V. et al. (2017) - Automatic bad channel deteciton in intracranial
% electroencephalographic recordings using ensemble machine learning

% ensure input dimensions (1 dim - channels) 
if size(sig,1) ~= numCh
    sig = sig'; 
end 

% get channel neighbours in the specified neighbourhood

chan2corr = neighbours(nbrs);

% local correlation

CC = zeros(numCh,1);
for ch = 1:numCh
    ccg = zeros(1,length(chan2corr{ch}));
    for ch2 = 1:length(chan2corr{ch})
        c = corrcoef(sig(ch,:), sig(chan2corr{ch}(ch2),:));
        ccg(ch2) = c(1,2);
    end
    CC(ch,1) = mean(ccg);
end

badch_diags{1} = CC; 
disp('step 1/9: local cc computed!')

% local (median) variance

V = zeros(numCh,1);
for ch = 1:numCh
    v = zeros(1,length(chan2corr{ch}));
    v_base = var(sig(ch,:));
    for ch2 = 1:length(chan2corr{ch})
        v(ch2) = var(sig(chan2corr{ch}(ch2),:));
    end
    med_v = median(v); 
    V(ch,1) = v_base/med_v;
end

badch_diags{2} = V;

disp('step 2/9: local variance computed!')
% global variance (variance of individual time series)

Vglob = var(sig'); 
badch_diags{3} = Vglob; 
disp('step 3/9: global var computed!')

% global (mean/median) deviation
MU = zeros(numCh,1); 
MED = zeros(numCh,1); 

for ch = 1:numCh

    mu_base = mean(sig(ch,:));
    med_base = median(sig(ch,:));

    mu = mean(sig(chan2corr{ch},:),'all');
    md = median(sig(chan2corr{ch},:),'all');
  
    MU(ch,1) = abs(mu_base-mu);
    MED(ch,1) = abs(med_base-md);

end

badch_diags{4} = MU;
badch_diags{5} = MED;
disp('step 4/9: local mean deviation computed!')
disp('step 5/9: local median deviation computed!')
% kurtosis of amplitude dist

K = kurtosis(sig',0); 
badch_diags{6} = K;
disp('step 6/9: kurtosis computed!')

% local (median) amplitude ratio  %not sure understand why this works/is
% indicative

AMPr = zeros(numCh,1); 

for ch = 1:numCh

    amp_r = max(sig(ch,:))-min(sig(ch,:)); % channels' amplitude range
    ampr_nbr = max(sig(chan2corr{ch},:),[],2)-min(sig(chan2corr{ch},:),[],2);

    AMPr(ch,1) = median((amp_r*ones(length(ampr_nbr),1))./ampr_nbr);
end

badch_diags{7} = AMPr;  
disp('step 7/9: local (median) amplitude ratio computed!')

% local (median) gradient (for high-freq. (noisy) activity)

G = zeros(numCh,1);
% use gradient or diff?

for ch = 1:numCh
    Gloc = zeros(length(chan2corr{ch}),size(sig,2));
    g_base = mean(gradient(sig(ch,:))); %or median? y do they use mean in the paper? 

    for ch2 = 1:length(chan2corr{ch})
        Gloc(ch2,:) = gradient(sig(chan2corr{ch}(ch2),:));
    end

    g_med = median(Gloc,'all');  
    G(ch,1) = g_base/g_med; 

end
badch_diags{8} = G;

disp('step 8/9: local median gradient ratio computed!')
% Hurst exp. (long-term memory of time series)

H = hurst(sig,binsz,numCh); 
badch_diags{9} = H;
disp('step 9/9: Hurst exponent computed!')

% decriptor plots
if plot_flag
    figure
    title_lab = {'local cc','local var','global var','local dev (mean)','local dev (median)','kurtosis','amplitude ratio (median)','gradient ratio (median)','mean Hurst'};
    for i = 1:9
        subplot(3,3,i)
        if i ~= 9
            imagesc(reshape(badch_diags{i},16,16))
            colorbar
            title(title_lab{i})
        else
            imagesc(reshape(mean(badch_diags{i},2),16,16))
            colorbar
            title(title_lab{i})
        end
    end
end

end
