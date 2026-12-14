function [manifoldCircle] = computeManifoldCircle(manifold,p,numOfRays,velocity_prescalar,circleType)
%
% function [manifoldCircle] = computeManifoldCircle(manifold,p,numOfRays,velocity_prescalar,circleType)
% 
% Inputs:
%       manifold                - Input manifold
%       p                       - Centre of circle
% (opt) numOfRays               - Number of radii to compute (default 10)
% (opt) velocity_prescalar      - Initial scalar velocity of radii geodesics (circle radius essentially, default 1)
% (opt) circleType              - Type of connection to use, "levi-civita" (default), "alpha" or "dual"
%
% Outputs:
%       manifoldCircle - Structure containing radii geodesics
%
% computeManifoldCircle - Computes a circle on manifold at a point

    D = manifold.D;
    if D > 2
        error('computeManifoldCircle:manifoldDimensionNotSupported','Only circle computation on 2D manifolds supported for now.');
    end
    validateattributes(p, {'numeric'}, {'column', 'size', [D, 1]});

    if nargin < 3 || isempty(numOfRays)
        numOfRays = 10;
    end
    validateattributes(numOfRays, {'numeric'}, {'scalar', 'positive'});
    
    if nargin < 4 || isempty(velocity_prescalar)
        velocity_prescalar = 1;
    end
    validateattributes(velocity_prescalar, {'numeric'}, {'scalar', 'positive'});

    if nargin < 5
        circleType = "levi-civita";
    end
    validatestring(circleType, ["levi-civita", "alpha","dual"]);

    geoSolDirection = deg2rad(0:360/numOfRays:360);
    
    tspan = [0 1];
    gp = eval(subs(manifold.g,manifold.x,p));
    
    for psi = 1:length(geoSolDirection)
        fprintf("-I- Calculating geodesic %i (angle=%.2f)\n",psi,rad2deg(geoSolDirection(psi)));
        v = [cos(geoSolDirection(psi));sin(geoSolDirection(psi))];
        v = velocity_prescalar*v;
        norm_v = sqrt(v'*gp*v); 
        v = (velocity_prescalar/norm_v)*v;

        manifoldCircle.geodesic(psi) = solveGeodesicIVP(manifold,p,v,[],circleType);
        manifoldCircle.angle(psi) = geoSolDirection(psi);
        manifoldCircle.velocity(:,psi) = v;
    end
    manifoldCircle.center = p;
    manifoldCircle.velocity_prescalar = velocity_prescalar;

end