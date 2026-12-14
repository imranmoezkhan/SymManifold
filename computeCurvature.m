function [curvature] = computeCurvature(manifold,curvatureType)
% 
% function [curvature] = computeCurvature(manifold,curvatureType)
%
% Inputs:
%        manifold      - Input manifold
% (opt)  curvatureType - Type of manifold connection to use, "levi-civita" (default), "alpha" or "dual" 
%
% Outputs:
%        curvature     - Structure containing curvature tensors
%
% computeCurvature - Computes (3,1) Riemannian tensor where the raised
% index is last index. Also computes Riccian curvature tensor, scalar
% curvature matrix and scalar curvature

    
    if nargin < 2
        curvatureType = "levi-civita";
    end
    validatestring(curvatureType, ["levi-civita", "alpha","dual"]);

    D = manifold.D;
    gi = manifold.gi;
    x = manifold.x;
    if strcmpi(curvatureType,"levi-civita")
        christoffel = manifold.christoffel;
    end
    if strcmpi(curvatureType,"alpha")
        christoffel = manifold.alpha_christoffel;
    end
    if strcmpi(curvatureType,"dual")
        christoffel = manifold.dual_christoffel;
    end
    
    for i = 1:D
        for j = 1:D
            for k = 1:D
                for l = 1:D
                    %Riemann curvature tensor calculated using Christoffel
                    %symbol of 2nd kind
                    A = einSum(christoffel,[2 3],[j k],[1]);
                    B = einSum(christoffel,[1 2],[l i],[3]);
                    C = sum(A.*B,"all");
                    
                    E = einSum(christoffel,[2 3],[i k],[1]);
                    F = einSum(christoffel,[1 2],[l j],[3]);
                    G = sum(E.*F,"all");
                    Rie(i,j,k,l) = diff(christoffel(l,j,k),x(i)) - diff(christoffel(l,i,k),x(j)) + C - G; 
                end
            end
        end
    end

    for i = 1:D
        for k = 1:D
            Rie_exp = einSum(Rie,[2 3],[i k],[1 4]);
            Ric(i,k) = sum(Rie_exp,"all");
        end
    end

    for i = 1:D
        for k = 1:D
            H = einSum(gi,[1],[i],[2]);
            L = einSum(Ric,[2],[k],[1]);
            ScalarCurvatureMatrix(i,k) = sum(H.*L,"all");
        end
    end
    
    %Scalar curvature is commonly defined as the trace of the Scalar
    %Curvature Matrix
    ScalarCurvature = trace(ScalarCurvatureMatrix);

    curvature.Rie = Rie;
    curvature.Ric = Ric;
    curvature.ScalarCurvatureMatrix = ScalarCurvatureMatrix;
    curvature.ScalarCurvature = ScalarCurvature;
  

end