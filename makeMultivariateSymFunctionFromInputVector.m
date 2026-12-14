function [fcn_return] = makeMultivariateSymFunctionFromInputVector(input_vector,function_name,function_dimension)
%makeMultivariateSymFunctionFromInputVector - Creates a multivariate
%symbolic function with name "function_name"
%
%   makeMultivariateSymFunctionFromInputVector(my_var,my_func)
%   will make a symbolic function called my_func(my_var1,my_var2...my_varn)
%   in the calling workspace.
%
%   That is, it will look at the size of the symbolic my_var vector
%   and create a symbolic function my_func which has inputs of the elements
%   of my_var in the calling workspace.
%
%   my_func = makeMultivariateSymFunctionFromInputVector(my_var,my_func)
%   will also return the multivariate my_func symbolic function
%
%   makeMultivariateSymFunctionFromInputVector(my_var,my_func,function_dimension)
%   will make a symbolic function called my_func(my_var1,my_var2...my_varn)
%   with components my_func1(my_var1,my_var2...my_varn)
%                   my_func2(my_var1,my_var2...my_varn)
%                   my_func3(my_var1,my_var2...my_varn)
%                   ...
%                   until the number of dimensions of function_dimension
%                   in the calling workspace.
%   
%   my_func = ...
%       makeMultivariateSymFunctionFromInputVector(my_var,my_func,function_dimension)
%   will also return the multivariate my_func function as a MATLAB
%   column-vector called my_func (whose elements will be my_func1, my_func2..)
%
%   IMPORTANT: If "my_func" already exists in the calling workspace, it 
%   will be overwritten!
%
%   Inputs:
%       input_vector -> N-dimensional symbolic variable as a column-vector e.g
%                       of the type that is created by "syms my_var [N 1]"
%       function_name -> Desired function name as a string, e.g. "my_func"
%       function_dimension -> Optional integer that specifies the dimension
%                             of my_func. Default is 1 (i.e. scalar
%                             function)
%
%   Outputs:
%       fcn_return -> Optional. In the case of function_dimension not given
%                     or given as 1, the symbolic function will be
%                     returned. In the case of function_dimension > 1, a
%                     MATLAB column-vector "my_func" will be returned whose
%                     elements are [my_func1(my_var1,my_var2...);
%                                   my_func2(my_var1,my_var2...);
%                                   my_func3(my_var1,my_var2...);
%                                   ...                         
%                                                               ]
%
%   Note that the calling workspace will contain all these subfunctions 
%   anyway, so it is not strictly necessary to specify fcn_return.


    if nargin < 3
        function_dimension = 1; %default value 1, i.e. scalar function
    end

    if ~strcmp(class(input_vector),"sym")
        error("-F- First argument must be symbolic N-column variable vector.");
    end

    input_type = symType(input_vector);
    if ~(all((input_type == "variable"),'all')) || ~iscolumn(input_type)
        error("-F- First argument must be symbolic N-column variable vector.");
    end

    if ~(isstring(function_name))
        error("-F- Second argument must be desired function name as string.");
    end

    if ~(mod(function_dimension,1) == 0) || function_dimension < 1
        error("-F- Third argument must be the output function dimension as a positive integer.");
    end

    %Check if the function already exists. If it does, clear it.
    cmd = sprintf("exist(""%s"") == 1;",function_name);
    ise = evalin("caller",cmd);
    if ise
        cmd = sprintf("clear %s;",function_name);
        evalin("caller",cmd);
    end
    
    input_vector_size = size(input_vector);
    input_assumptions = assumptions; %the input_vector may have assumptions; save these for restoration later
    function_input_list = "";

    for i = 1:input_vector_size(1) %num of rows in input vector
        function_input_list = append(function_input_list,string(input_vector(i)));
        
        if i ~= input_vector_size(1) %no comma for the last one
            function_input_list = append(function_input_list,",");
        end

    end

    function_input_list = append("(",function_input_list,")");

    if function_dimension == 1
        function_prototype = append(function_name,function_input_list);
        cmd = sprintf("syms %s",function_prototype);
        evalin('caller',cmd);

        if nargout > 0
            eval(cmd);
            fcn_return = eval(function_name);
        end

    else
    
        for i = 1:function_dimension
            sub_function_name(i) = sprintf("%s%i",function_name,i);
            function_prototype = append(sub_function_name(i),function_input_list);
            cmd = sprintf("syms %s",function_prototype);
            evalin('caller',cmd);
            if nargout > 0
                eval(cmd);
            end
            cmd = sprintf("%s(%i,1)=%s;",function_name,i,sub_function_name(i));
            evalin('caller',cmd);
            if nargout > 0
                eval(cmd);
                fcn_return = eval(function_name);
            end
        end
        
    end

    %restore any assumptions that were cleared
    cmd = sprintf("assume(input_assumptions)");
    eval(cmd);

end