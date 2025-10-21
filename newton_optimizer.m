function [xend]=newton_optimizer(mesh, x0, rest_state,consParams)

%   The Newton solver employs matrix projection technology and uses Armijo line search.
%   

    %% 
    
    is_proj = true;  


    display_info = true;
    num_iter =1000;


    reg = 1e-8;  % Regularization coefficient
    max_step_size = 1.0;  
    x_tol = 1e-6;        
    f_tol = 1e-6;        
    grad_tol = 1e-5;
    
    
    % Constraint and Prescribed Displacement
    unconsInd = consParams.unconsInd;
    PreP = consParams.PrescribedPoints;
    r = consParams.r;

    % 
    DIM = length(unconsInd);
    I = speye(DIM);

    %% 
    for i = 1:num_iter
        if display_info
            fprintf('\nIteration: %d\n', i-1);
        end
        if r~=0
            for j= 1:numel(PreP)
                x0(PreP(j) * 3) = r-sqrt(r^2-x0(PreP(j) * 3-1)^2);
                
            end
        end
        % computer grad and Hessian
        tic;
        [f, grad, hessian] = obj_fun(mesh, x0, rest_state,unconsInd,is_proj,3);

        
        
        H = hessian;
        
        
        
        while condest(H) > 1e12 
            
            H = hessian + reg  * I;
            

            
            reg = max(2 * reg, 1e-16);

            if reg > 1e4 && is_proj_hess
                if ~is_proj
                    reg = 1e-6;
                    is_proj = true;
                    [f, grad, hessian] = obj_func(x0, grad, hessian, is_proj);
                    H = hessian;
                else
                    fprintf('Excessive regularization coefficient\n');
                    return;
                end
            end
        end
        
        % Solve Newton's equation: HΔx = -∇f
        neg_grad = -grad;
        
        delta_x = H \ neg_grad;          
        
        % armijo
       
        [rate,x_new,f_new] = backtracking_armijo;
        
        
        % update
        x0 = x_new;
        fnew = f_new;

        if ~is_proj
            reg = reg * 0.5;
            reg = max(reg, 1e-16);
        else
            reg = 1e-8;
        end

        figure(2);
        
        plotPlate(x0,mesh.F);
        

        if display_info
            fprintf('step size: %.4e,  Hessian: %d, Regularization coefficient: %.4e\n', rate, ~is_proj, reg);
            fprintf('f_old: %.6e, f_new: %.6e, grad norm: %.4e\n', f, fnew, norm(grad));
            fprintf('Δx_norm: %.4e, Δf: %.4e\n', norm(rate*delta_x), f-fnew);
        end
        
        if norm(grad) < grad_tol
            fprintf('Termination: The gradient norm satisfies the tolerance.(%.4e < %.4e)\n', norm(grad), grad_tol);
            break;
        end
        
        if norm(rate * delta_x) < x_tol
            fprintf('Termination: The variable has changed too little.(<%.1e), grad_norm = %.4e\n', x_tol, norm(grad));
            break;
        end
        
    end
    



    %% Armijo backtracking
    function [rate,x_new,f_new] = backtracking_armijo
    alpha = 0.3;   
    beta = 0.5;    
    rate = max_step_size;
    
    dir_deriv = grad' * delta_x;
    
    
    while true
       
    
        x_new = x0;
        x_new(unconsInd) = x_new(unconsInd) + rate * delta_x;
        [f_new, ~] = obj_fun(mesh, x_new, rest_state,unconsInd,false,1);
        
        % Armijo condition: f(x + αΔx) ≤ f(x) + αβ∇fᵀΔx
        if f_new <= f + alpha  * rate * dir_deriv
            break;
        end
        
        % update step size
        rate = beta * rate;
        
        if rate < 1e-8
            warning('The step size of the line search is too small: %.4e', rate);
            break;
        end
    end
    end
xend=x0;
end


