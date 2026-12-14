%% Example: Gaussian manifold
clear all;clc;close all;
%---Path setup---
if isempty(regexp(path, '.*SymManifold.*','once'))
    savepath pathdef.m
    symManifoldPath = extractBefore(pwd,"Examples");
    addpath(symManifoldPath,'-end');
end

rng(12); %Known convergence for gcpso

% Manifold for standard deviation parameterized Gaussian
syms x [2 1] real;
syms z real;
assumeAlso(x(2),'positive');
fd(x) = 1/(sqrt(2*pi*(x(2)^2))) * exp ( -( ((z-x(1))^2) / (2*(x(2)^2)) ) );
FIM = computeFIM(fd,x,z);
manifold = makeManifold(FIM,x);

% Dually connected manifold (alpha and -alpha connection)
T = simplify(computeACSkewnessTensor(fd,x,z));
alpha = 0.5;
manifold = makeStatisticalManifold(manifold,T,alpha);

% Initial point p and final point q for geodesic
p=[1.0610;0.1646]; q=[1.5;0.75]; 

% Solving geodesic BVP for Levi-Civita connection
[LC_geodesicPQ,LC_shootingPQ] = solveGeodesicBVP(manifold,p,q);

% Solving alpha and dual geodesics using gcpso solver
[alpha_geodesicPQ,alpha_shootingPQ] = solveGeodesicBVP(manifold,p,q,...
    "gcpso",[],[],[],[],"alpha");
[dual_geodesicPQ,dual_shootingPQ] = solveGeodesicBVP(manifold,p,q,...
    "gcpso",[],[],[],[],"dual");

% Graphing the geodesics
figure;hold;
scatter(p(1),p(2),'rx','HandleVisibility','off');
scatter(q(1),q(2),'rx','HandleVisibility','off');
h1=plot(LC_geodesicPQ.y_approx(1,:),LC_geodesicPQ.y_approx(2,:),'k','DisplayName','Levi-Civita Geodesic');
h2=plot(alpha_geodesicPQ.y_approx(1,:),alpha_geodesicPQ.y_approx(2,:),'r','DisplayName','$\alpha=0.5$ Geodesic');
h3=plot(dual_geodesicPQ.y_approx(1,:),dual_geodesicPQ.y_approx(2,:),'b','DisplayName','$\alpha=-0.5$ Geodesic');


datatip(h1,LC_geodesicPQ.y_approx(1,51),LC_geodesicPQ.y_approx(2,51),'FontSize',8);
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

datatip(h1,LC_geodesicPQ.y_approx(1,1),LC_geodesicPQ.y_approx(2,1),'FontSize',8);
datatip(h1,LC_geodesicPQ.y_approx(1,end),LC_geodesicPQ.y_approx(2,end),'FontSize',8);

box on;grid on;
legend('Interpreter','latex','Location','southeast');

%Filename='GaussianStatManifoldBVP';
%print('-depsc','-r600',Filename)

