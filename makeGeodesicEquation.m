function [geoeqn,geoeqn_func] = makeGeodesicEquation(christoffel,x)
%
% function [geoeqn,geoeqn_func] = makeGeodesicEquation(christoffel,x)
% 
% Inputs:
%       christoffel      - Christoffel symbols of Second Kind
%       x                - Vector of manifold coordinates
%
% Outputs:
%       geoeqn           - Symbolic geodesic equation
%       geoeqn_func      - Geodesic equation as MATLAB function (for numerical solution)
%
% makeGeodesicEquation - Makes symbolic and MATLAB function geodesic
% equations

    %D = size(y,1);
    D = size(christoffel,1);
    
    syms t real %time parameter for geodesic curve
    y = makeMultivariateSymFunctionFromInputVector(t,"y",D);

    dy_dt = diff(y,t);
    d2y_dt2 = diff(dy_dt,t);
    
    %F is the second term in the geodesic equation.
    %The w index is the number of equations in the geodesic equation
    %system. Remember this comes from the w index in the christoffel symbol and the
    %the 2nd derivative term of the geodesic equation.
    for w = 1:D
        for m = 1:D
            GA = einSum(christoffel,[1 2],[w m],[3]);
            GB(w,m) = sum(GA.*dy_dt(:).');
        end
        GC = einSum(GB,[1],[w],[2]);
        F(w,1) = sum(GC.*dy_dt(:).');
    end
    geo_x = d2y_dt2 + F;
    geo = subs(geo_x,x,y);
    syms geoeqn
    geoeqn = geo == 0;
    fprintf("-I- Processing symbolic geodesic equation and corresponding MATLAB function. This can take some time...\n");
    [V, ~] = odeToVectorField(geoeqn);
    geoeqn_func = matlabFunction(V,'vars',{'t','Y'});

end