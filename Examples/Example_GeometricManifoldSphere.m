%% Example: Geometric sphere manifold
clear all;clc;close all
%---Adding SymManifold to path---
if isempty(regexp(path, '.*SymManifold.*','once'))
    savepath pathdef.m
    symManifoldPath = extractBefore(pwd,"Examples");
    addpath(symManifoldPath,'-end');
end

manifoldName = "Sphere";

% Manifold position vector
syms x [2 1] real;
a = 1;
fx(x) = a*sin(x(2))*cos(x(1)); 
fy(x) = a*sin(x(2))*sin(x(1)); 
fz(x) = a*cos(x(2));
r(:,1) = [fx;fy;fz]; %position vector parameterized by fx,fy,fz

% Two points for geodesic BVP
p1 = [0;pi/2]; p2 = [pi/4;pi/6];

% One point, radius and number of rays for for manifold circle
p3 = [pi/4;pi/2]; circleRadius = 0.25; numRays = 10;

% Manifold functions
g = computeMetricFromPositionVector(r,x);
manifold = makeManifold(g,x);
curvature = computeCurvature(manifold); simplify(curvature.Rie)
[P1P2geodesic,s_sol] = solveGeodesicBVP(manifold,p1,p2); 
arcLengthP1P2 = calculateArcLength(manifold,P1P2geodesic.y_approx)
manifoldCircle = computeManifoldCircle(manifold,p3,numRays,circleRadius);

% Plotting manifold surface
lims = [0 2*pi;0 pi]; %parameter limits to plot manifold surface
h_fig=figure; h_ax = axes; hold(h_ax,"on");
fsurf(h_ax,r(1),r(2),r(3),[lims(1,:) lims(2,:)],'FaceAlpha',0.8);

% Plotting geodesic and circle
plotColorisedGeodesic(P1P2geodesic,h_ax,r);
plotManifoldCircle(manifoldCircle,h_ax,r)
plotManifoldCircleRays(manifoldCircle,h_ax,r);

xlabel('$x$','Interpreter','latex');
ylabel('$y$','Interpreter','latex');
zlabel('$z$','Interpreter','latex');
set(gca,'Gridlinestyle','--','fontname','Times');
set(findall(gcf,'-property','FontSize'),'FontSize',12);
box on;grid on;
set(gca,'View',[120 30]);

%Uncomment to print
%Filename=strcat('Figures\GeometricManifold',manifoldName);
%print('-depsc','-r600',Filename)