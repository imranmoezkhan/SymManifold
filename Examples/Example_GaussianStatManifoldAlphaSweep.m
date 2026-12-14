%Example: Alpha sweep on Gaussian manifold
clear all;clc;close all;
%---Path setup---
if isempty(regexp(path, '.*SymManifold.*','once'))
    savepath pathdef.m
    symManifoldPath = extractBefore(pwd,"Examples");
    addpath(symManifoldPath,'-end');
end

%rng(12);
rng(17);

syms x [2 1] real;
syms z real;
assumeAlso(x(2),'positive');

fd(x) = 1/(sqrt(2*pi*(x(2)^2))) * exp ( -( ((z-x(1))^2) / (2*(x(2)^2)) ) ); %std dev

FIM = computeFIM(fd,x,z);
T = simplify(computeACSkewnessTensor(fd,x,z));
manifold = makeManifold(FIM,x);

alphaVal = [0.25 0.5 1];

for i = 1:numel(alphaVal)
    statManifold(i) = makeStatisticalManifold(manifold,T,alphaVal(i));
end

p=[1.0610;0.1646]; q=[1.5;0.75]; 

[geodesicPQ,shootingPQ] = solveGeodesicBVP(manifold,p,q); %using fsolve

fprintf("-D- Computed geodesic\n");

for i = 1:numel(statManifold)
    [alpha_geodesicPQ_gcpso(i),alpha_shootingPQ_gcpso(i)] = solveGeodesicBVP(statManifold(i),p,q,"gcpso",[],[],[],[],"alpha"); 
    v_guess = alpha_shootingPQ_gcpso(i).v;
    [alpha_geodesicPQ(i),alpha_shootingPQ(i)] = solveGeodesicBVP(statManifold(i),p,q,"fsolve",v_guess,[],[],[],"alpha"); %using fsolve

    fprintf("-D- Computed alpha geodesic\n");

    [dual_geodesicPQ_gcpso(i),dual_shootingPQ_gcpso(i)] = solveGeodesicBVP(statManifold(i),p,q,"gcpso",[],[],[],[],"dual"); 
    v_guess = dual_shootingPQ_gcpso(i).v;
    [dual_geodesicPQ(i),dual_shootingPQ(i)] = solveGeodesicBVP(statManifold(i),p,q,"fsolve",v_guess,[],[],[],"dual"); %using fsolve
    fprintf("-D- Computed dual geodesic\n");
end




figure;hold;
scatter(p(1),p(2),'rx','HandleVisibility','off');
scatter(q(1),q(2),'rx','HandleVisibility','off');
h1=plot(geodesicPQ.y_approx(1,:),geodesicPQ.y_approx(2,:),'k','DisplayName','Levi-Civita Geodesic');
scatter(geodesicPQ.y_approx(1,51),geodesicPQ.y_approx(2,51),'k','filled','HandleVisibility','off');

colorSel = ['r','g','b','c','m','y'];

for i = 1:numel(statManifold)
    dpText = sprintf("$\\alpha=\\pm%.2f$ Geodesic",alphaVal(i));
    plot(alpha_geodesicPQ(i).y_approx(1,:),alpha_geodesicPQ(i).y_approx(2,:),colorSel(i),'DisplayName',dpText);
    scatter(alpha_geodesicPQ(i).y_approx(1,51),alpha_geodesicPQ(i).y_approx(2,51),colorSel(i),'filled','HandleVisibility','off');
    plot(dual_geodesicPQ(i).y_approx(1,:),dual_geodesicPQ(i).y_approx(2,:),colorSel(i),'DisplayName',dpText,'HandleVisibility','off');
    scatter(dual_geodesicPQ(i).y_approx(1,51),dual_geodesicPQ(i).y_approx(2,51),colorSel(i),'filled','HandleVisibility','off');
end

%--------------
%Making the figure nice for paper
xlabel('$\mu$','Interpreter','latex');
xlim([1 1.55]);
ylabel('$\sigma$','Interpreter','latex');
set(gca,'Gridlinestyle','--','fontname','Times');
set(findall(gcf,'-property','FontSize'),'FontSize',12);
%set(findall(gcf,'-property','LineWidth'),'LineWidth', 1.5);
box on;grid on;
legend('Interpreter','latex','Location','southeast');

Filename='GaussianStatManifoldBVPAlphaSweep';
%print('-depsc','-r600',Filename)