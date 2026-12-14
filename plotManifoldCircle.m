function [h_ax] = plotManifoldCircle(manifoldCircle, h_ax, r)
%
% function [h_ax] = plotManifoldCircle(manifoldCircle, h_ax, r)
% 
% Inputs:
%       manifoldCircle      - Input manifold circle structure
% (opt) h_ax                - Input figure handle (default empty, new handle will be created)
% (opt) r                   - Position vector (default empty)
%
% Outputs:
%       h_ax                - Returns handle to figure
%
% plotManifoldCircle - Plots circumference of manifoldCircle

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

    if ~isempty(r)
        x = symvar(r)';
        if size(x,1) ~= D
            error('plotManifoldCircle:tooManyVariablesInPositionVector','Position vector r has more variables than geodesic dimension. Expressions in r must contain no unknowns except for the coordinate variables.');
        end

        for psi = 1:numRays
            for i = 1:size(manifoldCircle.geodesic(psi).y_approx,2)
                ro(:,psi) = eval(subs(r,x,manifoldCircle.geodesic(psi).y_approx(:,end)));
            end
        end

        if size(r,1) == 3
            for psi = 1:numRays-1
                s1 = [ro(1,psi) ro(2,psi) ro(3,psi)];
                s2 = [ro(1,psi+1) ro(2,psi+1) ro(3,psi+1)];
                s = [s1;s2];
                pline = plot3(h_ax,s(:,1),s(:,2),s(:,3),'k','LineWidth',2);
            end
            set(gca,'View',[55 35]);
        end
        
        if size(r,1) == 2
            for psi = 1:numRays-1
                s1 = [ro(1,psi) ro(2,psi)];
                s2 = [ro(1,psi+1) ro(2,psi+1)];
                s = [s1;s2];
                pline = plot(h_ax,s(:,1),s(:,2),'k','LineWidth',2);
            end
        end
    end

    if isempty(r)
        for psi = 1:numRays - 1
            s1 = [manifoldCircle.geodesic(psi).y_approx(1,end) manifoldCircle.geodesic(psi).y_approx(2,end)];
            s2 = [manifoldCircle.geodesic(psi+1).y_approx(1,end) manifoldCircle.geodesic(psi+1).y_approx(2,end)];
            s = [s1;s2];
            pline = plot(h_ax,s(:,1),s(:,2),'k','LineWidth',2);
        end
    end

    
end