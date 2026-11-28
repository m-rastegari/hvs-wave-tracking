function H = hurst(sig,binsz,numCh)

% in theory should include the binsize and calculate per each interval/time
% bin, but for now use the whole signal period as a single bin (is it
% useful,representative?)

% Hurst exponent of time series reflecting its long term memory

% References:
% [1] Tuyisenge V. et al. (2017) - Automatic bad channel deteciton in intracranial
% electroencephalographic recordings using ensemble machine learning

% ensure input dimensions (1 dim - channels) 
if size(sig,1) ~= numCh
    sig = sig'; 
end 
if binsz == 1
    % calculate channel-wise mean amplitude
    MU = mean(sig,2);
    % mean-center
    sigc = sig - MU*ones(1,size(sig,2)); % shouldn't it be absolute?
    % compute cumulative channel deviation
    dev = sigc;
    % compute channel amplitude range
    R = max(dev,[],2) - min(dev,[],2); % dev of sig?
    % compute standard deviation
    S = std(sig,0,2);
    % get the Hurst exponent
    H = sqrt(log(R./S));
else
    n_bins = round(size(sig,2)/binsz);
    MU_tau = zeros(numCh,n_bins);  
    dev_tau = zeros(numCh,n_bins); 
    S_tau = zeros(numCh,n_bins);
    R_tau = zeros(numCh,n_bins);

    for i = 0:n_bins-1
        sig_tau = sig(:,1+i*binsz:min(binsz+i*binsz,size(sig,2))); 
        % calculate channel-wise mean amplitude 
        MU_tau(:,i+1) = mean(sig_tau,2);
        % mean-center
        cntr = sig_tau - MU_tau(:,i+1)*ones(1,size(sig_tau,2)); % shouldn't it be absolute?        
        % compute cumulative channel deviation
        dev_tau(:,i+1) = sum(cntr,2); 
        % 4. compute channel amplitude range
        R_tau(:,i+1) = max(cntr,[],2) - min(cntr,[],2); 
        % compute standard deviation
        S_tau(:,i+1) = std(sig_tau,0,2);
    end

    % get the Hurst exponent
    H = sqrt(log(R_tau./S_tau));
end
end