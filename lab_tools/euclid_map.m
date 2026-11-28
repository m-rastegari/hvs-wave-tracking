function rmap = euclid_map(x,y)

XI(:,1) = repmat([1:16]',16,1);
XI(:,2) = reshape(repmat([1:16], 16, 1),[],1); 

rmap =  euclid(repmat(x,256,1), repmat(y,256,1), XI(:,1), XI(:,2),'pixel'); 
rmap = reshape(rmap,16,16); 

end 