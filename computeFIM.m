function [FIM,dfdl_dx,d2fdl_dx2] = computeFIM(fd,x,z)
%
% function [FIM,dfdl_dx,d2fdl_dx2] = computeFIM(fd,x,z)
% 
% Inputs:
%       fd        - Input probability distribution
%       x         - Parameter vector of distribution
%       z         - Random variable of distribution
%
% Outputs:
%       FIM       - Fisher information matrix
%       dfdl_dx   - First derivative of score function
%       d2fdl_dx2 - Second derivative of score function
%
% computeFIM - Compute univariate Fisher information matrix from
% distribution

    if ~all(isSymType(fd,"expression")) 
        error('computeFIM:inputPDFUnexpected','Error. \n The input PDF fd must be a symbolic expression.\n');
    end
    
    if ~all(isSymType(x,"variable")) || ~iscolumn(x)
        error('computeFIM:inputParameterVectorUnexpected','Error. \n The PDF parameters x must be a column vector of symbolic variables.\n');
    end

    if ~all(isSymType(z,"variable")) 
        error('computeFIM:inputRVUnexpected','Error. \n The PDF random variable z must be a symbolic variable.\n');
    end

    
    D=size(x,1);
    fdl = log(fd);
    for i = 1:D
        dfdl_dx(i,1) = diff(fdl,x(i));
    end
    for i = 1:D
        for j = 1:size(dfdl_dx,1)
            d2fdl_dx2(i,j) = diff(dfdl_dx(j,1),x(i));
            FIM(i,j) = -int(d2fdl_dx2(i,j)*fd,z,[-inf,inf]);
        end
    end
    
end