function [arcLength, arcLengthSym] = calculateArcLength(manifold,y)
%
% function arcLength = calculateArcLength(manifold,y)
% 
% Inputs:
%        manifold - Input manifold structure
%        y        - Sequences of points that makes up arc
% Outputs:
%        arcLength - Output arc length
%
% calculateArcLength - Calculates length of arc on manifold using
% manifold differential length element

    D = manifold.D;
    ds = manifold.ds;
    dx = manifold.dx;
    x = manifold.x;
    o = y;
    
    for i=1:D
        ox(i,:) = mean([o(i,1:end-1);o(i,2:end)]); %interpolated coordinates from arc
        do(i,:) = diff(o(i,:)); %differential coordinate elements of arc        
    end
    
    for i=1:size(do,2)
        ds_o(:,i) = sqrt(subs(ds,[dx x],[do(:,i) ox(:,i)]));
    end
    arcLengthSym = sum(ds_o,"all");
    arcLength = double(arcLengthSym);
end