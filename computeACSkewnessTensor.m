function [C] = computeACSkewnessTensor(fd,x,z)
% function [C] = computeACSkewnessTensor(fd,x,z)
%
% Inputs:
%       fd      - Input probability distribution
%       x       - Parameter vector of distribution
%       z       - Random variable of distribution
%
% Outputs:
%       C       - Amari-Chentsov Skewness tensor
%
% computeFIM - Compute Amari-Chentsov Skewness tensor from distribution

    if ~all(isSymType(fd,"expression")) 
        error('computeACSkewnessTensor:inputPDFUnexpected','Error. \n The input PDF fd must be a symbolic expression.\n');
    end
    
    if ~all(isSymType(x,"variable")) || ~iscolumn(x)
        error('computeACSkewnessTensor:inputParameterVectorUnexpected','Error. \n The PDF parameters x must be a column vector of symbolic variables.\n');
    end

    if ~all(isSymType(z,"variable")) 
        error('computeACSkewnessTensor:inputRVUnexpected','Error. \n The PDF random variable z must be a symbolic variable.\n');
    end

    
    D=size(x,1);
    fdl = log(fd);
    for i = 1:D
        dfdl_dx(i,1) = diff(fdl,x(i));
    end
    
    for i = 1:D
        for j = 1:D
            for k = 1:D
                C(i,j,k) = int(dfdl_dx(i,1)*dfdl_dx(j,1)*dfdl_dx(k,1)*fd,z,[-inf,inf]);
            end
        end
    end

    
end