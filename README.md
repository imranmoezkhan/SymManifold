# README

SymManifold is a MATLAB package for differential and statistical manifolds. It 
enables users to construct a manifold from an arbitrary user-supplied manifold metric specified via symbolic expressions. 
Geometric properties such as the Christoffel symbols, curvature tensors and geodesic equation
are computed symbolically from the metric. The package also provides users numerical tools to solve manifold equations 
such as geodesic boundary value problems and arc length.

The package also has helper functions to compute the metric from the position vector for
geometric manifolds, and to compute the Fisher Information Metric from a probability density function 
for statistical manifolds. However, neither of these are necessary to construct the manifold, and users may supply their own
arbitrary metric.

## Functionality

- **Manifold construction** — builds manifold struct from metric (`makeManifold`). The dual connected structure 
of statistical manifolds or information manifolds can be specified using `makeStatisticalManifold` by additionally supplying 
the Amari–Chentsov tensor.

- **Geodesics and circles** — solves manifold geodesic ODE as an initial-value problem (`solveGeodesicIVP`) or as a boundary-value problem 
using the shooting method (`solveGeodesicBVP`). Both Levi-Civita and dual geodesics (for statistical/information manifolds) are supported.
Two optimisers are provided for the BVP shooting method solver: MATLAB's `fsolve` by default, and a meta-heurisitic solver 
Guaranteed Convergent Particle Swarm Optimiser (`GCPSO`) for harder BVPs.
A circle on the manifold is computed using `computeManifoldCircle` by specifying a centre point, radius and the number of circle rays to compute 
(the function makes repeated calls to `solveGeodesicIVP` to compute the circle rays).
  
- **Curvature** — symbolically computes the Riemann, Ricci and scalar curvature tensors (`computeCurvature`).
  
- **Arc length** — `calculateArcLength` for a computed geodesic.

Some additional helper functionality provided in the package:

- **Geometric and statistical metric computation** — For geometric manifolds, the `computeMetricFromPositionVector` function 
computes a metric from a position vector. For statistical manifolds, the `computeFIM` function computes symbolic FIM from a 
probability density, and `slepianBangsFIM` function computes the FIM for parameterised Gaussian distribution

- **Amari–Chentsov (AC) skewness tensor** - The `computeACSkewnessTensor` computes the AC tensor directly induced by the FIM. 
Note: this function does `not` help compute dual connections specified by divergence functions on information manifolds. Those must be 
derived manually as an AC tensor being used in `makeStatisticalManifold`.

- **Plotting** — `plotColorisedGeodesic`, `plotManifoldCircle`, `plotManifoldCircleRays` assist in plotting geodesics and circles with a colour map.

## Requirements

- MATLAB R2023b or later
- **Symbolic Math Toolbox** 
- **Optimization Toolbox** 

The package examples have also been tested to run on MATLAB Online Basic available for free:
https://www.mathworks.com/products/matlab-online/matlab-online-versions.html

## Setup

Clone the repository and add the package top level folder to the MATLAB path:

```matlab
git clone https://github.com/imranmoezkhan/SymManifold
cd SymManifold
addpath(genpath(pwd))
```

**MATLAB Online.** Upload the package to your user folder and run `addpath(genpath(pwd))`.

**Running the examples.** Each script in `Examples/` can be run directly from the `Examples/` folder:

```matlab
cd Examples
Example_GaussianManifoldBVP
```

## Quick example: Spherical geometric manifold

```matlab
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
```

## Quick example: Statistical manifold

Geodesic between two points on the univariate Gaussian manifold
\( \mathcal{N}(\mu,\sigma^2) \), parameterised by \( x = (\mu, \sigma) \):

```matlab
syms x [2 1] real
syms z real
assumeAlso(x(2), 'positive')

% density of N(mu, sigma^2), with mu = x(1), sigma = x(2)
fd(x) = 1/(sqrt(2*pi*x(2)^2)) * exp(-((z - x(1))^2)/(2*x(2)^2));

FIM = computeFIM(fd, x, z);   % symbolic Fisher information matrix
manifold = makeManifold(FIM, x);

p = [1.0610; 0.1646];
q = [1.5; 0.75];

[geodesic, shooting] = solveGeodesicBVP(manifold, p, q);
L = calculateArcLength(manifold, geodesic.y_approx);

plot(geodesic.y_approx(1,:), geodesic.y_approx(2,:), 'k')
xlabel('\mu'); ylabel('\sigma')
```

For alpha and dual geodesics, build a statistical manifold:

```matlab
T        = simplify(computeACSkewnessTensor(fd, x, z));
manifold = makeStatisticalManifold(manifold, T, 0.5);   % alpha = 0.5

alphaGeodesic = solveGeodesicBVP(manifold, p, q, "gcpso", [], [], [], [], "alpha"); %Using GCPSO solver for the BVP
dualGeodesic  = solveGeodesicBVP(manifold, p, q, "gcpso", [], [], [], [], "dual");
```

## Included examples

| Script | Functionality |

| `Example_Appendix_EinsteinSummation.m` | Einstein summation |

| `Example_GeometricManifoldSphere.m` | Geometric spherical manifold from a position vector (same as quick example above) |
| `Example_GeometricManifoldWarpedSphere.m` | Same as the sphere example but with a different position vector |

| `Example_GaussianManifoldProperties.m` | Symbolic computation of Gaussian manifold properties^. |
| `Example_GaussianManifoldBVP.m` | Geodesic BVP on the Gaussian manifold^.  |
| `Example_GaussianManifoldIVP.m` | Geodesic IVP from an initial point and velocity |

^Symbolic results for Gaussian manifold properties and the numerical result for BVP are exactly equivalent to results in literature here: 
Costa SI, Santos SA, Strapasson JE (2015). "Fisher information distance: A geometrical reading." Discrete Applied Mathematics, 197, 59–69

^Gaussian manifold scalar curvature result verifiable here: 
Curvature result verifiable from: Sharp JA, Browning AP, Burrage K, Simpson MJ (2022). “Parameter estimation and uncertainty quantification 
using information geometry.” Journal of the Royal Society Interface, 19(189), 20210940

| `Example_GaussianStatManifoldProperties.m` | Dually connected statistical manifold properties |
| `Example_GaussianStatManifoldAlphaSweep.m` | Sweep of alpha parameter for dual connections|

## Function and structure reference

A listing of the package's core functions and structures is in: Docs/List of functions and structures.pdf


## Citation

The package was developed for the following publication that applies geodesic interpolation to radio maps:

> Khan, I. M., Wang, X., Moran, W., & Rowe, W. S. T. (2025). *Radio Map
> Interpolation Using Geodesics on Statistical Manifolds*. IEEE SmartIOT 2025.

The package has an accompanying manuscript that provides detailed instructions and explanations of the
examples in the Example folder:
https://github.com/imranmoezkhan/SymManifoldPaper

If you use this package, please cite the manuscript or the publication.

## Licence

Add a `LICENSE` file (e.g. MIT or BSD-3) before release.