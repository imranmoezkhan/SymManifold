%% Example: Gaussian manifold
clear all;clc;close all;
%---Path setup---
if isempty(regexp(path, '.*SymManifold.*','once'))
    savepath pathdef.m
    symManifoldPath = extractBefore(pwd,"Examples");
    addpath(symManifoldPath,'-end');
end

rng(12); %Known convergence for gcpso

% Standard deviation parameterized Gaussian
syms x [2 1] real;
syms z real;
assumeAlso(x(2),'positive');
fd(x) = 1/(sqrt(2*pi*(x(2)^2))) * exp ( -( ((z-x(1))^2) / (2*(x(2)^2)) ) );
FIM = computeFIM(fd,x,z);
manifold = makeManifold(FIM,x);

p=[1.0610;0.1646]; q=[1.5;0.75]; 

[manifold_geodesicPQ,manifold_shootingPQ] = solveGeodesicBVP(manifold,p,q);
fprintf("-D- Computed manifold geodesic\n");

arcLength = calculateArcLength(manifold,manifold_geodesicPQ.y_approx)

T = simplify(computeACSkewnessTensor(fd,x,z));
alpha = 0.5;
manifold = makeStatisticalManifold(manifold,T,alpha);

[alpha_geodesicPQ,alpha_shootingPQ] = solveGeodesicBVP(manifold,p,q,"gcpso",[],[],[],[],"alpha");
fprintf("-D- Computed alpha geodesic\n");

[dual_geodesicPQ,dual_shootingPQ] = solveGeodesicBVP(manifold,p,q,"gcpso",[],[],[],[],"dual");
fprintf("-D- Computed dual geodesic\n");

arcLength = calculateArcLength(manifold,alpha_geodesicPQ.y_approx)
arcLength = calculateArcLength(manifold,dual_geodesicPQ.y_approx)

figure;hold;
scatter(p(1),p(2),'rx','HandleVisibility','off');
scatter(q(1),q(2),'rx','HandleVisibility','off');
h1=plot(manifold_geodesicPQ.y_approx(1,:),manifold_geodesicPQ.y_approx(2,:),'k','DisplayName','Levi-Civita Geodesic');
h2=plot(alpha_geodesicPQ.y_approx(1,:),alpha_geodesicPQ.y_approx(2,:),'r','DisplayName','$\alpha=0.5$ Geodesic');
h3=plot(dual_geodesicPQ.y_approx(1,:),dual_geodesicPQ.y_approx(2,:),'b','DisplayName','$\alpha=-0.5$ Geodesic');


datatip(h1,manifold_geodesicPQ.y_approx(1,51),manifold_geodesicPQ.y_approx(2,51),'FontSize',8);
datatip(h2,alpha_geodesicPQ.y_approx(1,51),alpha_geodesicPQ.y_approx(2,51),'FontSize',8);
datatip(h3,dual_geodesicPQ.y_approx(1,51),dual_geodesicPQ.y_approx(2,51),'FontSize',8);

%%--------------
%Making the figure nice for paper
xlabel('$\mu$','Interpreter','latex');
xlim([1 1.55]);
ylabel('$\sigma$','Interpreter','latex');
set(gca,'Gridlinestyle','--','fontname','Times');
set(findall(gcf,'-property','FontSize'),'FontSize',12);
set(findall(gcf,'-property','LineWidth'),'LineWidth', 1.5);

datatip(h1,manifold_geodesicPQ.y_approx(1,1),manifold_geodesicPQ.y_approx(2,1),'FontSize',8);
datatip(h1,manifold_geodesicPQ.y_approx(1,end),manifold_geodesicPQ.y_approx(2,end),'FontSize',8);

box on;grid on;
legend('Interpreter','latex','Location','southeast');

%Filename='GaussianStatManifoldBVP';
%print('-depsc','-r600',Filename)

fprintf(">> manifold.alpha_christoffel\n");
manifold.alpha_christoffel
fprintf(">> manifold.dual_christoffel\n");
manifold.dual_christoffel

alpha_curvature = computeCurvature(manifold,"alpha");
dual_curvature = computeCurvature(manifold,"dual");

fprintf(">> alpha_curvature.ScalarCurvature\n");
alpha_curvature.ScalarCurvature
fprintf(">> dual_curvature.ScalarCurvature\n");
dual_curvature.ScalarCurvature

fprintf(">> alpha_curvature.Rie\n");
lowerCurvatureTensorIndex(alpha_curvature.Rie,manifold.g,manifold.D)

fprintf(">> dual_curvature.Rie\n");
lowerCurvatureTensorIndex(dual_curvature.Rie,manifold.g,manifold.D)
