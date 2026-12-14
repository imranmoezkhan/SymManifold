function [geodesic] = solveGeodesicIVP(manifold,p,v,t_delta,geodesicType)
%
% function [geodesic] = solveGeodesicIVP(manifold,p,v,t_delta,geodesicType)
%
% 
% Inputs:
%       manifold      - Input manifold structure
%       p             - Point on manifold
%       v             - Initial velocity at point p
% (opt) t_delta       - Step size for geodesic integration over [0 1]. Default=0.01
% (opt) geodesicType  - Type of geodesic: "levi-civita" (default), "alpha" or "dual" 
%
% Outputs:
%       geodesic          - Structure containing geodesic
%
% solveGeodesicIVP - Computes the geodesic at a point with an initial velocity on a manifold
    
    D = manifold.D;

    validateattributes(p, {'numeric'}, {'column', 'size', [D, 1]});
    validateattributes(v, {'numeric'}, {'column', 'size', [D, 1]});

    if nargin < 4 || isempty(t_delta)
        t_delta = 0.01;
    end
    validateattributes(t_delta, {'numeric'}, {'scalar', 'positive','>',0,'<',1});

    if nargin < 5
        geodesicType = "levi-civita";
    end
    validatestring(geodesicType, ["levi-civita", "alpha","dual"]);

    if strcmpi(geodesicType,"levi-civita")
        geoeqn_func = manifold.geoeqn_func;
    end
    if strcmpi(geodesicType,"alpha")
        geoeqn_func = manifold.alpha_geoeqn_func;
    end
    if strcmpi(geodesicType,"dual")
        geoeqn_func = manifold.dual_geoeqn_func;
    end
    
    tspan = [0 1];
    
    %Initial condition vector for ode45 solver is [Y_2D;Y_2D-1;Y_2D-2;...;Y2;Y1]
    %That is: for each solution dimension, the pair of initial conditions 
    ic = zeros(2*D,1);
    ic(odd(1,2*D)) = flip(p);
    ic(even(1,2*D)) = flip(v);

    ysol = ode45(geoeqn_func,tspan,ic);
    t_end = ysol.x(end);
    if t_end ~= 1
        warn_msg = sprintf("Geodesic only solved until t=%f, not solved until t=1.",t_end);
        warning("solveGeodesicIVP:incompleteGoedesicSolution",warn_msg);
    end

    tsamp = 0:t_delta:t_end;
    y_ext = deval(ysol,tsamp);

    o_ext = flip(y_ext(odd(1,2*D),:));
    v_ext = flip(y_ext(even(1,2*D),:));
    t_ext = tsamp;

    geodesic.type = "ivp";
    geodesic.ysol = ysol;
    geodesic.y_approx = o_ext;
    geodesic.v_approx = v_ext;
    geodesic.t_approx = t_ext;

    geodesic.cond1 = p;
    geodesic.cond2 = v;

end