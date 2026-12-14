%% Example: Application of statistical manifolds to Time-Of-Arrival (TOA)
% and Time-Difference-Of-Arrival (TDOA) sensor localization

clear all;clc;close all
%---Path setup---
if isempty(regexp(path, '.*SymManifold.*','once'))
    savepath pathdef.m
    symManifoldPath = extractBefore(pwd,"Examples");
    addpath(symManifoldPath,'-end');
end

% Anchor locations and distance model
syms a [2 1] real
a1=[1;1];a2=[-1;1];a3=[-1;-1];a4=[1;-1];
a_Loc=[a1 a2 a3 a4];
syms theta [2 1] real %theta is (x,y)
d_theta = norm(theta-a); d_theta = rewrite(d_theta,"sqrt"); s_sig = 1;

% TOA measurement mean vector and covariance matrix
for i = 1:size(a_Loc,2)
    a_Dist = subs(d_theta,a,a_Loc(:,i));
    mu_toa(i,1) = a_Dist;
end
sig_toa = diag(repmat(s_sig,size(mu_toa,1),1));

% TDOA measurement mean vector and covariance matrix
a_Diff = [2 1;3 1;4 1]; numOfMeas = size(a_Diff,1);
for i = 1:numOfMeas
    anchorDistDiff = subs(d_theta,a,a_Loc(:,a_Diff(i,1)))...
        - subs(d_theta,a,a_Loc(:,a_Diff(i,2)));
    mu_tdoa(i,1) = anchorDistDiff;
end
sig_tdoa = repmat(s_sig,numOfMeas,1) + diag(repmat(s_sig,numOfMeas,1));

% TOA and TDOA FIM and manifolds
TOA_FIM = slepianBangsFIM(theta,mu_toa,sig_toa);
TOA_Manifold = makeManifold(TOA_FIM,theta);
TDOA_FIM = slepianBangsFIM(theta,mu_tdoa,sig_tdoa);
TDOA_Manifold = makeManifold(TDOA_FIM,theta);

% Point p inside convex hull, and point q outside convex hull
p=[0.55;0.35]; q=[-1.15;-0.25];
% Circle radius v, and number of rays
v=0.5; numOfRays = 36;

% Circles at p and q on TOA and TDOA manifolds
circleP_toa = computeManifoldCircle(TOA_Manifold,p,numOfRays,v);
circleQ_toa = computeManifoldCircle(TOA_Manifold,q,numOfRays,v);

circleP_tdoa = computeManifoldCircle(TDOA_Manifold,p,numOfRays,v);
circleQ_tdoa = computeManifoldCircle(TDOA_Manifold,q,numOfRays,v);


%%

figure;hold;
h1=gca;
for i = 1:size(a_Loc,2)
    scatter(h1,a_Loc(1,i),a_Loc(2,i),'r','filled','HandleVisibility','off');
end
plotManifoldCircle(circleP_toa,h1);
plotManifoldCircleRays(circleP_toa,h1);

plotManifoldCircle(circleQ_toa,h1);
plotManifoldCircleRays(circleQ_toa,h1);

%--------------
%Making the figure nice for publication
xlim([-3.5 3.5]);ylim([-3.5 3.5]);

set(gca,'fontsize',10,'Gridlinestyle','--','fontname','Times');
set(findall(gcf,'-property','FontSize'),'FontSize',14,'FontName', 'Times New Roman');
set(findall(gcf,'-property','LineWidth'),'LineWidth', 1.5);
box on;%grid on;

px = [0.7 0.625];py = [0.65 0.575]; 
pstring = sprintf("TOA manifold\ncircle at point p");
annotation('textarrow',px,py,'String',pstring,'FontSize',10,'FontName', 'Times New Roman');

qstring = sprintf("TOA manifold\ncircle at point q");
qx = [0.3 0.35];qy = [0.6 0.525]; %quite good
annotation('textarrow',qx,qy,'String',qstring,'FontSize',10,'FontName', 'Times New Roman');

Filename='two_point_toamanifold_circles_annotated';

%print('-depsc','-r600',Filename)

%%

figure;hold;
h2=gca;
for i = 1:size(a_Loc,2)
    scatter(h2,a_Loc(1,i),a_Loc(2,i),'r','filled','HandleVisibility','off');
end
plotManifoldCircle(circleP_tdoa,h2);
plotManifoldCircleRays(circleP_tdoa,h2);
plotManifoldCircle(circleQ_tdoa,h2);
plotManifoldCircleRays(circleQ_tdoa,h2);


%--------------
%Making the figure nice for publication
xlim([-3.5 3.5]);ylim([-3.5 3.5]);

set(gca,'fontsize',10,'Gridlinestyle','--','fontname','Times');
set(findall(gcf,'-property','FontSize'),'FontSize',14,'FontName', 'Times New Roman');
set(findall(gcf,'-property','LineWidth'),'LineWidth', 1.5);
box on;%grid on;

px = [0.7 0.625];py = [0.65 0.585]; 
pstring = sprintf("TDOA manifold\ncircle at point p");
annotation('textarrow',px,py,'String',pstring,'FontSize',10,'FontName', 'Times New Roman');

qstring = sprintf("TDOA manifold\ncircle at point q");
qx = [0.3 0.35];qy = [0.6 0.535]; %quite good
annotation('textarrow',qx,qy,'String',qstring,'FontSize',10,'FontName', 'Times New Roman');

Filename='two_point_tdoamanifold_circles_annotated';

%print('-depsc','-r600',Filename)