function [dist] = euclid(X1,Y1,X2,Y2,spacing) %euclid(p1, p2)
% [dist] = euclid(x1,y1,x2,y2)
% computes Euclidean distance between 2 points on a grid (units?pixels?)

%[x1,y1] = ind2sub([16,16],p1);
%[x2,y2] = ind2sub([16,16],p2);
if strcmp(spacing,'pixel')
    dist = sqrt((Y2-Y1).^2 + (X2 - X1).^2);

elseif strcmp(spacing,'um')
    dist =zeros(length(X1),1);
    for i = 1:length(X1)
        x1 = X1(i); x2 = X2(i);
        y1 = Y1(i); y2 = Y2(i);

        if all([x1,x2] == [8,9]) | all([x1,x2] == [9,8])
            dx = 860;
        else
            dx = 500;
        end

        if all([y1,y2] == [8,9]) | all([y1,y2] == [9,8])
            dy = 2600;
        else
            dy = 500;
        end

        dist(i,1) = sqrt(dy^2+dx^2);

    end
end

end
