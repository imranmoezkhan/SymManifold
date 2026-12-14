%Example: Gaussian manifold BVP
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
FIM = computeFIM(fd,x,z);
manifold = makeManifold(FIM,x);

%Fisher average between points p and q below is is: M=[1.1400;0.3711]
%Reference: Costa SI, Santos SA, Strapasson JE (2015). "Fisher information distance: A geometrical
%reading." Discrete Applied Mathematics, 197, 59–69. ISSN 0166-218X.
p=[1.0610;0.1646]; q=[1.5;0.75]; 

[geodesicPQ,shootingPQ] = solveGeodesicBVP(manifold,p,q); %using fsolve
shootingPQ.v
arcLength = calculateArcLength(manifold,geodesicPQ.y_approx)

figure;hold;plot(geodesicPQ.y_approx(1,:),geodesicPQ.y_approx(2,:),'k');

%--------------
%Making the figure nice for paper
h=gca;
h=h.Children;
datatip(h,geodesicPQ.y_approx(1,1),geodesicPQ.y_approx(2,1),'FontSize',8);
datatip(h,geodesicPQ.y_approx(1,end),geodesicPQ.y_approx(2,end),'FontSize',8);
datatip(h,geodesicPQ.y_approx(1,51),geodesicPQ.y_approx(2,51),'FontSize',8);
xlabel('$\mu$','Interpreter','latex');
xlim([0.75 1.75]);
ylabel('$\sigma$','Interpreter','latex');
set(gca,'Gridlinestyle','--','fontname','Times');
set(findall(gcf,'-property','FontSize'),'FontSize',12);
set(findall(gcf,'-property','LineWidth'),'LineWidth', 1.5);
box on;grid on;
Filename='GaussianManifoldBVP';
%print('-depsc','-r600',Filename)