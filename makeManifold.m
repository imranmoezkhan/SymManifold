function [manifold] = makeManifold(g,x)
% 
% function [manifold] = makeManifold(g,x)
%
% Inputs:
%        g        - Metric tensor
%        x        - Coordinates symbolic column vector
%
% Outputs:
%        manifold - Structure containing manifold
%
% makeManifold - Makes Riemannian manifold structure from metric tensor (g)
% and vector of coordinates (x)

    if ~all(isSymType(g,"expression"),'all') || ~isequal(size(g,1),size(g,2))
        error('makeManifold:inputMetricUnexpected','Error. \n The manifold metric g must be a square matrix of symbolic expressions.\n');
    end

    if ~all(isSymType(x,"variable")) || ~iscolumn(x)
        error('makeManifold:inputCoordinatesUnexpected','Error. \n The manifold coordinates x must be a column vector of symbolic variables.\n');
    end

    D = size(x,1); %D is the manifold dimension

    gi = inv(g); %metric tensor in contravariant indices

    for i=1:D
        for j=1:D
            for k=1:D
                dg_dx(i,j,k) = diff(g(i,j),x(k));
            end
        end
    end

    dx = [];
    for i=1:D
        cmd = sprintf("syms d%s real;dx=vertcat(dx,d%s);",x(i),x(i)); %Hacky way to create dx vector without knowing symbolic names in user-supplied x
        eval(cmd);
    end
    for i=1:D
        for j=1:D
            ds_terms(i,j) = g(i,j)*dx(i)*dx(j); %metric expression
        end
    end
    ds = sum(ds_terms,"all");

    %Christoffel symbol of 1st kind
    for w = 1:D
        for m = 1:D
            for n = 1:D
                christoffel_FK(w,n,m) = 0.5 * (dg_dx(m,w,n) + dg_dx(n,w,m) - dg_dx(m,n,w));
            end
        end
    end
    %Christoffel symbol of 2nd kind
    for w = 1:D
        for m = 1:D
            for n = 1:D
                christoffel(w,m,n) = sum(einSum(gi,[1],[w],[2]).*einSum(christoffel_FK,[2 3],[m n],[1]),"all"); 
            end
        end
    end
   
    [geoeqn,geoeqn_func] = makeGeodesicEquation(christoffel,x);
 
    manifold.D = D;
    manifold.x = x;
    manifold.dx = dx;
    manifold.ds = ds;
    manifold.g = g;
    manifold.dg_dx = dg_dx;
    manifold.gi = gi;
    manifold.christoffel = christoffel;
    manifold.geoeqn = geoeqn; %manifold geodesic equation
    manifold.geoeqn_func = geoeqn_func; %geodesic equation as matlab function

    manifold.property = "Riemannian";

end

