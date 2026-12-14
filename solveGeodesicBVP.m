function [geodesic,shootingSolution] = solveGeodesicBVP(manifold, p, q, s_solver, v_guess, t_delta, optim_opts, ode_opts, geodesicType)
%
% function [geodesic,shootingSolution] = solveGeodesicBVP(manifold, p, q, s_solver, v_guess, t_delta, optim_opts, ode_opts, geodesicType)
% 
% Inputs:
%        manifold      - Input manifold structure
%        p, q          - Two points on the manifold
% (opt)  s_solver      - Shooting method solver: "fsolve" (default) or "gcpso"
% (opt)  v_guess       - Initial guess for the shooting vector. Default=0.5*((q-p)/(norm(q-p)));
% (opt)  t_delta       - Step size for geodesic integration over [0 1]. Default=0.01
% (opt)  optim_opts    - Optimization options as optimoptions structure
% (opt)  ode_opts      - ODE solver options as odeset structure
% (opt)  geodesicType  - Type of geodesic: "levi-civita" (default), "alpha" or "dual" 
%
% Outputs:
%        geodesic          - Structure containing geodesic
%        shootingSolution  - Structure with shooting solution details
%
% solveGeodesicBVP - Computes the geodesic between two points on a manifold
% using the shooting method

    D = manifold.D;

    validateattributes(p, {'numeric'}, {'column', 'size', [D, 1]});
    validateattributes(q, {'numeric'}, {'column', 'size', [D, 1]});

    if nargin < 4
        s_solver = "fsolve"; %default solver
    end
    validatestring(s_solver, ["fsolve", "gcpso"]);

    if nargin < 5 || isempty(v_guess)
        v_guess = 0.5*((q-p)/(norm(q-p)));
    end
    validateattributes(v_guess, {'numeric'}, {'column', 'size', [D, 1]});

    if nargin < 6 || isempty(t_delta)
        t_delta = 0.01;
    end
    validateattributes(t_delta, {'numeric'}, {'scalar', 'positive','>',0,'<',1});

    if nargin < 7 
        optim_opts = [];
    end

    if nargin < 8 
        ode_opts = [];
    end

    if nargin < 9
        geodesicType = "levi-civita";
    end
    validatestring(geodesicType, ["levi-civita", "alpha","dual"]);

    if strcmpi(geodesicType,"levi-civita")
        geoeqn_func = manifold.geoeqn_func;
    end
    if strcmpi(geodesicType,"alpha")
        geoeqn_func = manifold.alpha_geoeqn_func;
    end
    if strcmpi(geodesicType,"dual")
        geoeqn_func = manifold.dual_geoeqn_func;
    end
    
    if ~isempty(ode_opts)
        odeOpts = odeset(ode_opts{:});  
    else
        odeOpts = odeset(ode_opts);  
    end

    %SHOOTING METHOD SOLVERS
    if strcmpi(s_solver,"fsolve")
        if isempty(optim_opts)
            optim_opts = {'fsolve','TolX',1e-8,'TolFun',1e-6,'MaxFunctionEvaluations',2500,'MaxIterations',1000,'Display','iter','Algorithm','levenberg-marquardt'};
        end
        optimOpts = optimoptions(optim_opts{:});
        [v,fval,exitflag,output,jacobian] = fsolve(@bc,v_guess,optimOpts);
    end

    if strcmpi(s_solver,"gcpso")
        if isempty(optim_opts)
            bounds = [-5*(q-p) 5*(q-p)]; %xMin and xMax for gcpso depend on p and q
            lb(1:D,1) = min(bounds,[],'all');
            ub(1:D,1) = max(bounds,[],'all');
            optim_opts = {'swarmSize',100,'xMin',lb,'xMax',ub,'MaxIter',1000,'diffTolCount',10,'fTol',1e-3,'vLim',1,'diffTol',1e-4,'stopAtZero',true};
        end
        [v,fval,exitflag,output] = GCPSO(@bc, D ,optim_opts{:});
        jacobian = [nan nan; nan nan]; %No jacobian calculations from PSO
    end

    %SOLVING ODE WITH BOUNDARY CONDITIONS
    tspan = [0 1];

    ic = zeros(2*D,1); %Initial conditions in MATLAB are given from highest index to lowest
    ic(odd(1,2*D)) = flip(p);
    ic(even(1,2*D)) = flip(v);

    ysol = ode45(geoeqn_func,tspan,ic);
    t_end = ysol.x(end);
    if t_end ~= 1
        warn_msg = sprintf("Geodesic only solved until t=%f, not solved until t=1.",t_end);
        warning("solveGeodesicBVP:incompleteGoedesicSolution",warn_msg);
    end

    tsamp = 0:t_delta:t_end;
    y_ext = deval(ysol,tsamp);

    o_ext = flip(y_ext(odd(1,2*D),:));
    v_ext = flip(y_ext(even(1,2*D),:));
    t_ext = tsamp;

    geodesic.type = "bvp";
    geodesic.ysol = ysol;
    geodesic.y_approx = o_ext;
    geodesic.v_approx = v_ext;
    geodesic.t_approx = t_ext;

    geodesic.cond1 = p;
    geodesic.cond2 = q;

    shootingSolution.v = v;
    shootingSolution.fval = fval;
    shootingSolution.exitflag = exitflag;
    shootingSolution.output = output;
    shootingSolution.jacobian = jacobian;



    function bc_error = bc(x)
        vel = x;
        
        ic_guess = zeros(2*D,1);
        ic_guess(odd(1,2*D)) = flip(p);
        ic_guess(even(1,2*D)) = flip(vel);
        
        tspan_s = [0 1];
        
        ysol_s = ode45(geoeqn_func,tspan_s,ic_guess,odeOpts);
        
        o_approx = flip(ysol_s.y(odd(1,2*D),:));

        bc_error = o_approx(:,end) - q;
        bc_error = norm(bc_error);        
    end

end


