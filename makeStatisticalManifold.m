function [manifold] = makeStatisticalManifold(manifold,T,alpha)
%
%  function [manifold] = makeStatisticalManifold(manifold,T,alpha)
%
%  Inputs:
%       manifold      - Input Riemannian manifold structure
%       T             - Cubic symmetric Amari-Chentsov tensor
%       alpha         - Alpha value for dual connections
%
%  Outputs:
%       manifold          - Statistical manifold structure with dual connection
%
% makeStatisticalManifold - Makes statistical manifold structure from
% Riemannian manifold structure and Amari-Chentsov tensor

    if ~all(isSymType(T,"expression"),'all') || numel(size(T))~=3 || ~isequal(size(T,1),size(T,2),size(T,3))
        error('makeStatisticalManifold:inputCubicTensorUnexpected','Error. \n The tensor T must be a cubic tensor of symbolic expressions.\n');
    end

    if ~any(strcmpi(manifold.property,"Riemannian"))
        error('makeStatisticalManifold:inputManifoldUnexpected','Error. \n The input manifold must be a Riemannian manifold.\n');
    end

    D = manifold.D; 
    dg_dx = manifold.dg_dx;
    gi = manifold.gi;
    x = manifold.x;
  
    %Dual connection christoffels
    for w = 1:D
        for m = 1:D
            for n = 1:D
                    alpha_christoffel_FK(w,n,m) = 0.5 * (dg_dx(m,w,n) + dg_dx(n,w,m) - dg_dx(m,n,w)) - (alpha/2)*T(w,m,n);
                    dual_christoffel_FK(w,n,m) = 0.5 * (dg_dx(m,w,n) + dg_dx(n,w,m) - dg_dx(m,n,w)) + (alpha/2)*T(w,m,n);
            end
        end
    end
    for w = 1:D
        for m = 1:D
            for n = 1:D
                    alpha_christoffel(w,m,n) = sum(einSum(gi,[1],[w],[2]).*einSum(alpha_christoffel_FK,[2 3],[m n],[1]),"all"); 
                    dual_christoffel(w,m,n) = sum(einSum(gi,[1],[w],[2]).*einSum(dual_christoffel_FK,[2 3],[m n],[1]),"all"); 
            end
        end
    end

    [alpha_geoeqn,alpha_geoeqn_func] = makeGeodesicEquation(alpha_christoffel,x);
    [dual_geoeqn,dual_geoeqn_func] = makeGeodesicEquation(dual_christoffel,x);

    manifold.T = T;
    manifold.alpha = alpha;

    manifold.alpha_christoffel = alpha_christoffel;
    manifold.dual_christoffel = dual_christoffel;
    manifold.alpha_geoeqn = alpha_geoeqn; 
    manifold.dual_geoeqn = dual_geoeqn; 
    manifold.alpha_geoeqn_func = alpha_geoeqn_func; 
    manifold.dual_geoeqn_func = dual_geoeqn_func; 

    manifold.property = [manifold.property "dual"];

end

