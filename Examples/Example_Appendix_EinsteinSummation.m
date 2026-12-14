%Example: Einstein summation notation
clear all; clc; close all;
%---Path setup---
if isempty(regexp(path, '.*SymManifold.*','once'))
    savepath pathdef.m
    symManifoldPath = extractBefore(pwd,"Examples");
    addpath(symManifoldPath,'-end');
end

syms A [4 4 4 4]
FI = [2 3]; FV = [1 1]; SI = [1 4];
fprintf(">> A_sum = einSum(A, FI, FV, SI)\n");
A_sum = einSum(A, FI, FV, SI)

FI = [2 3]; FV = [1 2]; SI = [1 4];
fprintf(">> A_sum = einSum(A, FI, FV, SI)\n");
A_sum = einSum(A, FI, FV, SI)
