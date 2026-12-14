%Example: Gaussian manifold properties
clear all;clc;close all;
%---Path setup---
if isempty(regexp(path, '.*SymManifold.*','once'))
    savepath pathdef.m
    symManifoldPath = extractBefore(pwd,"Examples");
    addpath(symManifoldPath,'-end');
end

syms x [2 1] real;
syms z real;
assumeAlso(x(2),'positive');

fd(x) = 1/(sqrt(2*pi*(x(2)^2))) * exp ( -( ((z-x(1))^2) / (2*(x(2)^2)) ) ); %std dev

FIM = computeFIM(fd,x,z)
manifold = makeManifold(FIM,x);

fprintf(">> manifold.ds\n"); %Just printing out the command as it would be input in command window
manifold.ds
fprintf(">> manifold.christoffel\n");
manifold.christoffel
fprintf(">> manifold.geoeqn\n");
manifold.geoeqn

curvature = computeCurvature(manifold);
fprintf(">> curvature.Rie\n");
curvature.Rie
fprintf(">> curvature.Ric\n");
curvature.Ric
fprintf(">> curvature.ScalarCurvatureMatrix\n");
curvature.ScalarCurvatureMatrix
fprintf(">> curvature.ScalarCurvature\n");
curvature.ScalarCurvature