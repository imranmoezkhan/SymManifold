function [h_ax] = plotManifoldCircleRays(manifoldCircle, h_ax, r)
%
% function [h_ax] = plotManifoldCircleRays(manifoldCircle, h_ax, r)
%
% 
% Inputs:
%       manifoldCircle      - Input manifold circle structure
% (opt) h_ax                - Input figure handle (default empty, new handle will be created)
% (opt) r                   - Position vector (default empty)
%
% Outputs:
%       h_ax                - Returns handle to figure
%
% plotManifoldCircleRays - Plots and colourizes the radii of a
% manifoldCircle
    
    if nargin < 2 || isempty(h_ax)
        figure;
        h_ax = axes;
    end
    hold(h_ax,"on");

    numRays = numel(manifoldCircle.geodesic);
    D = size(manifoldCircle.geodesic(1).y_approx,1);

    if nargin < 3
        r = [];
    end

    if isempty(r)
        for psi = 1:numRays
            pline(psi) = plot(manifoldCircle.geodesic(psi).y_approx(1,:),manifoldCircle.geodesic(psi).y_approx(2,:),'k','LineWidth',1);
        end
    end

    if ~isempty(r) %position vector supplied
        x = symvar(r)';
        if size(x,1) ~= D
            error('plotManifoldCircleRays:tooManyVariablesInPositionVector','Position vector r has more variables than geodesic dimension. Expressions in r must contain no unknowns except for the coordinate variables.');
        end

        for psi = 1:numRays
            for i = 1:size(manifoldCircle.geodesic(psi).y_approx,2)
                ro(:,i) = eval(subs(r,x,manifoldCircle.geodesic(psi).y_approx(:,i)));
            end
            if size(ro,1) == 2
                pline(psi) = plot(ro(1,:),ro(2,:),'k','LineWidth',2);
            end
            if size(ro,1) == 3
                pline(psi) = plot3(ro(1,:),ro(2,:),ro(3,:),'k','LineWidth',2);
            end
        end

        set(gca,'View',[55 35]);
    end

    cd = [uint8(jet(size(manifoldCircle.geodesic(1).y_approx,2))*255) uint8(ones(size(manifoldCircle.geodesic(1).y_approx,2),1))*255]';
    drawnow;
    for psi=1:numRays
        set(pline(psi).Edge, 'ColorBinding','interpolated', 'ColorData',cd)
    end
    
end