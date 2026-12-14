function [T] = einSum(A,FI,FV,SI)
%
% function [T] = einSum(A,FI,FV,SI)
% 
% Inputs:
%       A  - the structure to perform Einstein summation expansion over
%       FI - the "fixed indices" of the structure (i.e. those we don't want to expand)
%       FV - the current values for the fixed indices
%       SI - the summation indices we want the sum to expand over
%
% Outputs:
%       T  - Expanded terms
%
% Einstein summation expansion
% Example test case:
% clear all;clc;close all
% syms A [5 3 5 6]
% FI = [2 4]; FV = [2 3]; SI = [1 3];
    
    if isvector(A)
        if isrow(A)
            T = A(:).';
            return
        end
        T = A(:);
        return
    end

    SI_size = size(A,SI); 
    %SI_size = unique(size(A,SI)); 
    ind = nan(1,length(size(A)));  

    for i=1:size(FI,1)
        ind(FI) = FV;
    end
    for i=1:SI_size
        ind(SI) = i;
        ind_cell = num2cell(ind);
        T_sum(i) = A(sub2ind(size(A),ind_cell{:}));
    end
    
    T = T_sum;

    %No need for T_sum variable, but leaving it here if checks need to be
    %added before returning T, those can be done on T_sum

end