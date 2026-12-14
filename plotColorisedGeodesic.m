function [h_ax] = plotColorisedGeodesic(geodesic, h_ax, r)

    if nargin < 2 || isempty(h_ax)
        figure;
        h_ax = axes;
    end
    hold(h_ax,"on");

    D = size(geodesic.y_approx,1);

    if nargin < 3
        r = [];
    end

    if ~isempty(r)
        x = symvar(r)';
        if size(x,1) ~= D
            error('plotGeodesic:tooManyVariablesInPositionVector','Position vector r has more variables than geodesic dimension. Expressions in r must contain no unknowns except for the coordinate variables.');
        end
        for i=1:size(geodesic.y_approx,2)
            ro(:,i) = eval(subs(r,x,geodesic.y_approx(:,i)));
        end
        if size(r,1) == 3
            pline = plot3(h_ax,ro(1,:),ro(2,:),ro(3,:),'k','LineWidth',2);
            set(gca,'View',[55 35]);
        end
        if size(r,1) == 2
            pline = plot(h_ax,ro(1,:),ro(2,:),'k','LineWidth',2);
        end
    end

    if isempty(r)
        pline = plot(h_ax,geodesic.y_approx(1,:),geodesic.y_approx(2,:),'k','LineWidth',1);
    end
    
    cd = [uint8(jet(size(geodesic.t_approx,2))*255) uint8(ones(size(geodesic.t_approx,2),1))*255]';
    drawnow;
    set(pline.Edge, 'ColorBinding','interpolated', 'ColorData',cd)
    
    
end