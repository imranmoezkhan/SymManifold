function [sol, fout, exitflag, iter] = GCPSO(f, n, varargin)
%
% function [sol, fout, exitflag, iter] = GCPSO(f, n, varargin)
%
% Inputs:
%        f       - Handle to objective function
%        n       - Dimensionality of the search space
%
% Outputs:
%        sol      - Solution vector
%        fout     - Function value at solution
%        exitflag - If 1, the diffTolCount is reached (i.e. stable sol)
%                   If 2, function zero was found
%                   If -1, diffTolCount wasn't reached.
%        iter     - Structure containing the swarm particle and global positions, velocities and performance over all epochs, useful for debugging.
%
% Please check GCPSO_parseInputs() function in file for full list of
% optional arguments and their defaults.
%
% This Guaranteed convergence PSO is my implementation from the algorithm
% development in Engelbrecht's book:
% Computational Intelligence: An Introduction, Second Edition 
% A.P. Engelbrecht, 2007 John Wiley & Sons, Ltd
% Check Chapter 16 and follow the step-by-step development from page 289
% to page 316 (Section 16.5.1). For a quick overview of parameters, 
% Section 16.4 (page 312) has a nice list.
    
    %Inputs are parsed and default values applied in function below
    inputs = GCPSO_parseInputs(f, n, varargin{:});
    
    %Required parameters
    f = inputs.f; %Objective function
    n = inputs.n; %Dimensionality of search space

    %Optional parameters
    s = inputs.swarmSize; %Number of particles
    xMin = inputs.xMin; %Max of search space
    xMax = inputs.xMax; %Min of search space
    MaxIter = inputs.MaxIter; %Max number of iterations
    diffTolCount = inputs.diffTolCount; %Count to stop iterations if no improvement

    %Optional internal parameters with defaults
    diffTol = inputs.diffTol; %Tolerance of derivative
    fTol = inputs.fTol; %Tolerance of function
    vLim = inputs.vLim; %Clamp velocities option
    c1 = inputs.c1; %Individual contribution
    c2 = inputs.c2; %Swarm contribution
    w = inputs.w; %Particle weight
    numSucc = inputs.numSucc; %Number of consecutive successes
    numFail = inputs.numFail; %Number of consecutive failures
    rad = inputs.rad; %Stagnation adaptation radius
    vMax = inputs.vMax; %Max allowable velocity
    vMin = -inputs.vMax; %Min allowable velocity
    xI = inputs.xI; %User-defined position initialization - todo later
    sw = inputs.sw; %Stagnant particle's weight
    debugDisplay = inputs.debugDisplay;
    stopAtZero = inputs.stopAtZero;
   
    swarm.fmin = inf;

    xI(:,end+1:s) = nan;

    p_pos = zeros(n,s,MaxIter+1);
    p_vel = zeros(n,s,MaxIter+1);
    p_f = zeros(n,s,MaxIter+1);
    p_fmin = zeros(n,s,MaxIter+1);
    p_posmin = zeros(n,s,MaxIter+1);
    g_fmin = zeros(n,MaxIter+1);
    g_xmin = zeros(n,MaxIter+1);
    g_minIdx = zeros(n,MaxIter+1);

    for i = 1:s
        if i == 1
            p(i).x = ((xMax - xMin) / 2) + xMin; 
        else
            if ~all(isnan(xI(:,i-1)))
                p(i).x = xI(:,i-1);
            else
                p(i).x = unifrnd(xMin, xMax); 
            end
        end
        p(i).f = f(p(i).x); 

        p(i).v = zeros([1 n])';
        if ~isnan(fTol)
            if p(i).f < fTol
                p(i).f = 0;
            end
        end
        p(i).xmin = p(i).x;
        p(i).fmin = p(i).f;
        
        if p(i).fmin < swarm.fmin
            swarm.xmin = p(i).xmin;
            swarm.fmin = p(i).fmin;
            pminIdx = i;
        end

        %Store iteration results for output
        p_pos(:,i,1) = p(i).x;
        p_vel(:,i,1) = p(i).v;
        p_f(:,i,1) = p(i).f;
        p_fmin(:,i,1) = p(i).fmin;
        p_posmin(:,i,1) = p(i).xmin;
        g_fmin(:,1) = swarm.fmin;
        g_xmin(:,1) = swarm.xmin;
        g_minIdx(:,1) = pminIdx;
    end

    prev_fmin = 0;
    succCount = 0;
    failCount = 0;
    noDiffCount = 0;
    exitflag = [];
    
    for j = 1:MaxIter
        %Start of iteration
        for i = 1:s
            %Update velocity
            vel = w*p(i).v + c1*rand([1 n])'.*(p(i).xmin - p(i).x) + c2*rand([1 n])'.*(swarm.xmin - p(i).x);
            if i == pminIdx
                vel = -p(i).x + swarm.xmin + sw*p(i).v + rad*(1-2*rand([1 n])');
            end
            %Clamp velocity (if needed)
            if vLim == 1
                vel = max(vel, vMin);
                vel = min(vel, vMax);
            end
            p(i).v = vel;

            %Update position
            pos = p(i).x + p(i).v;
            if i == pminIdx
                pos = p(i).x + sw*p(i).v + rad*(1-2*rand([1 n])');
            end
            %Clamp position in search space/constraints
            pos = max(pos, xMin);
            pos = min(pos, xMax);
            p(i).x = pos;
            
            %Evaluate the objective function to within fTol
            p(i).f = f(p(i).x);
            if ~isnan(fTol)
                if p(i).f < fTol
                    p(i).f = 0;
                end
            end
            
            %Update the particle and swarm best positions and function values
            if p(i).f < p(i).fmin
                p(i).xmin = p(i).x;
                p(i).fmin = p(i).f;
                if p(i).fmin < swarm.fmin
                    swarm.xmin = p(i).xmin;
                    swarm.fmin = p(i).fmin;
                    pminIdx = i;
                end
            end

            %Store iteration results for output
            p_pos(:,i,j+1) = p(i).x;
            p_vel(:,i,j+1) = p(i).v;
            p_f(:,i,j+1) = p(i).f;
            p_fmin(:,i,j+1) = p(i).fmin;
            p_posmin(:,i,j+1) = p(i).xmin;
            g_fmin(:,j+1) = swarm.fmin;
            g_xmin(:,j+1) = swarm.xmin;
            g_minIdx(:,j+1) = pminIdx;
        end

        %Check stopping criteria
        if stopAtZero && swarm.fmin == 0
            exitflag = 2;
            break;
        end
        if abs(swarm.fmin - prev_fmin) <= diffTol
            noDiffCount = noDiffCount + 1;
            if noDiffCount >= diffTolCount
                exitflag = 1;
                break;
            end
        else
            noDiffCount = 0;
        end

        %End of current iteration
        if debugDisplay
            fprintf("-D- Iteration: %i. Function value: %.5f. Iterations without improvement: %i. \n", j, swarm.fmin,noDiffCount);
        end
        
        %Prepare for next iteration:
        %Update number of consecutive successes/fails in improvement
        %(global convergence part)
        if swarm.fmin ~= prev_fmin
            succCount = succCount + 1;
            failCount = 0;
        else
            succCount = 0;
            failCount = failCount + 1;
        end
        %Update best particle search radius 
        if succCount > numSucc
            rad = 2*rad;
        elseif failCount > numFail
            rad = 0.5*rad;
        end
        prev_fmin = swarm.fmin;

    end
    
    if isempty(exitflag)
        exitflag = -1;
    end
    %TODO: Add an output here before exiting in case debugDisplay not is
    %not on, or we exited because function zero is reached
    sol = swarm.xmin;
    fout = swarm.fmin;

    iter.p_pos = p_pos;
    iter.p_vel = p_vel;
    iter.p_f = p_f;
    iter.p_fmin = p_fmin;
    iter.p_posmin = p_posmin;
    iter.g_fmin = g_fmin;
    iter.g_xmin = g_xmin;
    iter.g_minIdx = g_minIdx;
    iter.iterations = j;

end



function out = GCPSO_parseInputs(varargin)

    ip = inputParser;
    ip.KeepUnmatched = true; %Make this true for now
    ip.PartialMatching = false;

    %Parse the required parameters first
    addRequired(ip, 'f', @(x) isa(x, 'function_handle'));
    addRequired(ip, 'n', @(x) validateattributes(x, {'numeric'}, {'scalar', 'positive', 'integer'}));
    
    %Parse just the required inputs and retrieve as needed
    parse(ip, varargin{:});
    n = ip.Results.n;

    %Optional parameters with defaults
    def_s = 10; %Default swarms size, i.e. 10 particles
    def_xMax = 2000 * ones(n, 1); %Default max range of search space, i.e. column vector with entries = 2000
    def_xMin = -def_xMax; %Default min range of search space, i.e. column vector with entries = -2000
    def_MaxIter = 1000; %Default max epochs, i.e. 1000
    def_diffTolCount = 10; %Default number of epochs to wait without improvement before ending, i.e. 10
    addParameter(ip, 'swarmSize', def_s, @(x) validateattributes(x, {'numeric'}, {'scalar', 'positive', 'integer'}));
    addParameter(ip, 'xMin', def_xMin, @(x) validateattributes(x, {'numeric'}, {'size', [n, 1]}));
    addParameter(ip, 'xMax', def_xMax, @(x) validateattributes(x, {'numeric'}, {'size', [n, 1]}));
    addParameter(ip, 'MaxIter', def_MaxIter, @(x) validateattributes(x, {'numeric'}, {'scalar', 'positive', 'integer'}));
    addParameter(ip, 'diffTolCount', def_diffTolCount, @(x) validateattributes(x, {'numeric'}, {'scalar', 'positive', 'integer'}));

    parse(ip,varargin{:});
    
    % Name-value pairs with defaults
    def_diffTol = 1e-5; %Default improvement tolerance of function between epochs i.e. 1e-5
    def_fTol = nan; %Default tolerance of function (i.e. should we consider small enough changes the same?)
    def_vLim = 1; %Default clamping of velocities 1=yes, 0=no. Default yes
    def_w = 0.55; %Default particle weight
    def_c1 = 2.05; %Default individual particle contribution to velocity
    def_c2 = 2.05; %Default swarm contribution to velocity
    def_numSucc = 15; %Default number of consecutive successes before updating best particle search radius
    def_numFail = 5; %Default number of consecutive failures before updating best particle search radius
    def_rad = 1; %Default stagnation adaptation radius
    def_vMax = 0.2*(ip.Results.xMax - ip.Results.xMin); %Default max velocity (dependent on user input, not def_xMax/def_xMin)
    %def_xI = nan(n,(ip.Results.swarmSize-1));
    def_xI = nan(n,1); %Default for particle positions. Initialised later or some can be user supplied
    def_stopAtZero = false; %Default for display debug information
    def_display = true; %Default for display debug information
    addParameter(ip, 'diffTol', def_diffTol, @(x) validateattributes(x, {'numeric'}, {'scalar', 'positive'}));
    addParameter(ip, 'fTol', def_fTol, @(x) validateattributes(x, {'numeric'}, {'scalar', 'positive'}));
    addParameter(ip, 'vLim', def_vLim, @(x) islogical(x) || (x == 0 || x == 1));
    addParameter(ip, 'w', def_w, @(x) validateattributes(x, {'numeric'}, {'scalar'}));
    addParameter(ip, 'c1', def_c1, @(x) validateattributes(x, {'numeric'}, {'scalar'}));
    addParameter(ip, 'c2', def_c2, @(x) validateattributes(x, {'numeric'}, {'scalar'}));
    addParameter(ip, 'numSucc', def_numSucc, @(x) validateattributes(x, {'numeric'}, {'scalar', 'positive', 'integer'}));
    addParameter(ip, 'numFail', def_numFail, @(x) validateattributes(x, {'numeric'}, {'scalar', 'positive', 'integer'}));
    addParameter(ip, 'rad', def_rad, @(x) validateattributes(x, {'numeric'}, {'scalar', 'positive'}));
    addParameter(ip, 'vMax', def_vMax, @(x) validateattributes(x, {'numeric'}, {'size', [n, 1]}));
    addParameter(ip, 'xI', def_xI, @(x) validateattributes(x, {'numeric'}, {'size', [n, nan]}))
    addParameter(ip, 'stopAtZero', def_stopAtZero, @(x) islogical(x) || (x == 0 || x == 1));
    addParameter(ip, 'debugDisplay', def_display, @(x) islogical(x) || (x == 0 || x == 1));
    
    %User may have supplied a c1 and c2. If so, adapt cf to them
    parse(ip, varargin{:});
    c1 = ip.Results.c1; c2 = ip.Results.c2; ct = c1+c2; gamma = 1;
    def_sw = 2*gamma/abs(2-ct-sqrt(ct*(ct-4)));
    addParameter(ip, 'sw', def_sw, @(x) validateattributes(x, {'numeric'}, {'scalar', 'positive'}));
    
    % Parse final time
    ip.KeepUnmatched = false; %switch off for final parse
    parse(ip, varargin{:});
    
    % After parsing, check if xMin and xMax are both given and satisfy min
    % max relationship
    if ~isempty(ip.Results.xMin) && ~isempty(ip.Results.xMax)
        if any(ip.Results.xMin > ip.Results.xMax)
            error('gcpso:InvalidxRange', 'Each element of xMin must be smaller than the corresponding element of xMax.');
        end
    elseif (~isempty(ip.Results.xMin) && isempty(ip.Results.xMax)) || (isempty(ip.Results.xMin) && ~isempty(ip.Results.xMax))
        error('gcpso:MissingxRange','If one limit (min/max) of the search space has been provided, then the other limit must be provided.')
    end

    if ~isempty(ip.Results.xI)
        if size(ip.Results.xI,2) > ip.Results.swarmSize-1
            error('gcpso:xItooLarge','Initial particle position matrix should one less than the swarm size: s - 1')
        end
    end

    out = ip.Results;

end