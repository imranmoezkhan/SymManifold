function [R_l] = lowerCurvatureTensorIndex(R,g,D)
%
%function [R_l] = lowerCurvatureTensorIndex(R,g,D)
%
% Inputs:
%        R   - Riemannian curvature tensor computed by computeCurvature
%        g   - Manifold metric tensor
%        D   - Manifold dimension
%
% Outputs:
%        R_l - (4,0) Riemannian tensor
%
% lowerCurvatureTensorIndex - Lower last index of Riemannian tensor (R),
% using metric tensor (g), also requires dimensionality of manifold (D)

    for i = 1:D
        for j = 1:D
            for k = 1:D
                for l = 1:D
                    A = einSum(g,[1],[l],[2]);
                    B = einSum(R,[1 2 3],[i j k],[4]);
                    R_l(i,j,k,l) = sum(A.*B,"all");
                end
            end
        end
    end
end