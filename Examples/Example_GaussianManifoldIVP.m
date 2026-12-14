%Example: Gaussian manifold IVP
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

p=[1.0610;0.1646]; v=2.3771;
numOfRays = 144;
circleP = computeManifoldCircle(manifold,p,numOfRays,v);

h=plotManifoldCircle(circleP);
plotManifoldCircleRays(circleP,h);

%--------------
%Making the figure nice for publication
h=scatter(circleP.center(1,1),circleP.center(2,1),'k.');
datatip(h,circleP.center(1,1),circleP.center(2,1),'FontSize',8);

xlabel('$\mu$','Interpreter','latex');
ylabel('$\sigma$','Interpreter','latex');
set(gca,'Gridlinestyle','--','fontname','Times');
set(findall(gcf,'-property','FontSize'),'FontSize',12);
set(findall(gcf,'-property','LineWidth'),'LineWidth', 1.5);
box on;grid on;
Filename='GaussianManifoldIVP';
%print('-depsc','-r600',Filename)

