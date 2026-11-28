function neighbourchans = neighbours(varargin)

[stp, grenze, dims,method] = DefaultArgs(varargin,{2,[1 16],[16 16],'step'});

NumCh = dims(1)*dims(2);

switch method
    case 'step'

        % get the possible shifts for each channel given the stepsize
        Coord(:,1) = reshape(repmat([1:dims(1)],dims(2),1),[],1); %column dim (y)
        Coord(:,2) = reshape(repmat([1:dims(2)]',1,dims(1)),[],1); % row dim (r)
        steps = [-stp:stp];
        allShifts(:,1) = reshape(repmat(steps',1,length(steps)),[],1);
        allShifts(:,2) = reshape(repmat(steps, length(steps),1),[],1);
        allShifts(allShifts(:,1) == 0 & allShifts(:,2) == 0,:) = [];
        %
        % AllShifts(:,:,1) = Coord(:,1)+allShifts(:,1)';
        % AllShifts(:,:,2) = Coord(:,2)+allShifts(:,2)';
        % erlaubt = ~any(AllShifts < grenze(1) | AllShifts > grenze(2),3);

        % find the neighbours (could make into a separate function)
        neighbourchans = cell(NumCh,1);
        for ch = 1:NumCh
            [r,c] = ind2sub([dims(1),dims(2)],ch);
            rind = r + allShifts(:,2);
            cind = c + allShifts(:,1);
            erlaubt = all([rind,cind] > grenze(1)-1 & [rind,cind] < grenze(2)+1,2);
            neighbourchans{ch} = sub2ind([16 16],rind(erlaubt),cind(erlaubt));
        end
    case 'euclid'
        neighbourchans = zeros(NumCh,NumCh);
        for ch = 1:NumCh
            [r,c] = ind2sub([dims(1),dims(2)],ch);
            neighbourchans(:,ch) = reshape(euclid_map(r,c),[],1);
        end
end
end