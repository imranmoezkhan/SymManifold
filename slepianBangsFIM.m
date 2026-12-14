function FIM = slepianBangsFIM(theta, mu, sigma)
%
% function FIM = slepianBangsFIM(theta, mu, sigma)
%
% Inputs:
%       theta       - Parameter vector
%       mu          - Mean vector
%       sigma       - Covariance matrix
%
% Outputs:
%       FIM          - Fisher Information Matrix
%
% slepianBangsFIM - Slepian-Bangs Formula for the Fisher Information Matrix of multivariate
% Gaussian distribution:
% FIM(i,j) = dmu_dtheta(i)' * inv(sigma) * dmu_dtheta(j) + 
%               trace(dsigma_dtheta(i) * inv(sigma) * dsigma_dtheta(j) * inv(sigma))
    
%Number of model parameters
numParam = size(theta,1);
sigma_inv = inv(sigma);

for i = 1:numParam
    for j = 1:numParam
        FIM(i,j) = diff(mu,theta(i)).'*sigma_inv*diff(mu,theta(j)) + 0.5 * trace(sigma_inv*diff(sigma,theta(i))*sigma_inv*diff(sigma,theta(j)));
    end
end

end
