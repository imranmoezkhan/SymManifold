function [g, dr_dx, d2r_dx2] = computeMetricFromPositionVector(r,x)
% 
% function [g, dr_dx, d2r_dx2] = computeMetricFromPositionVector(r,x)
%
% Inputs:
%        r       - Position vector of manifold surface
%        x       - Coordinates symbolic column vector
%
% Outputs:
%        g       - Manifold metric
%        dr_dx   - First derivative of position vector w.r.t coordinates
%        d2r_dx2 - Second derivative of position vector w.r.t coordinates
%
% computeMetricFromPositionVector - Computes metric tensor and first and
% second position vector derivatives from manifold's position vector

    if ~all(isSymType(x,"variable")) || ~iscolumn(x)
        error('makeGeometricManifold:inputCoordinateVectorUnexpected','Error. \n The manifold coordinate vector x must be a column vector of symbolic variables.\n');
    end
    D=size(x,1); %D is the manifold dimension
    if ~iscolumn(r) || ~all(isSymType(r,"expression")) 
        error('makeGeometricManifold:inputPositionVectorUnexpected','Error. \n The manifold position vector r must be a column vector of symbolic variables.\n');
    end

    for i=1:D
        dr_dx(:,i) = diff(r,x(i)); %derivative of pos vector wrt to coordinates
    end
    for i=1:D
        for j=1:D
            d2r_dx2(:,i,j) = diff(dr_dx(:,i),x(j)); %2nd derivative pos vec - we don't do anything with it, but no harm returning it
        end
    end

    for i=1:D
        for j=1:D
            %g(i,j) = dot(dr_dx(:,i),dr_dx(:,j)); %metric tensor (covariant)
            g(i,j) = sum(dr_dx(:,i).*dr_dx(:,j),'all'); %this is to remove conj in the dot-product when making an "abstract" manifold
        end
    end

end

