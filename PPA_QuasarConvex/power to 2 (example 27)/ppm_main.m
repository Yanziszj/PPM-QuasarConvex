function [xk,X,F,time,k_iter]=ppm_main(x0,max_outer,tol_outer,lambda)
    % PPM main solver for minimizing nonconvex f(x)
    % Initialize
tic;
global q1;  global  q2; global k;  global  N;
global a; global b; global c;  global d;    
%     xk = [1.2; -0.8]*100;         % initial point (must not be zero)
%     lambda = 0.5;             % proximal parameter
%     max_outer = 20;           % number of PPM iterations
%     tol_outer = 1e-5;
xk =x0;
Error = [];
X=[];
X = [X xk];
F = [];
F = [F;f_eval_only(x0, q1, q2, k, a, b, c, d)];
    
    

    % PPM iterations
    for k_iter = 1:max_outer
%         fprintf('PPM Iteration %d, ||xk|| = %.4e\n', k_iter, norm(xk));
%         lambada = 1\k_iter^2;
%         lambda = log(k_iter*0.1+1);
%         lambda =10;
        xk1 = newton_ppm(xk, xk, lambda, q1, q2, k, a, b, c, d, 10000, 1e-8);
        
%         g_xk1 = grad_f(xk1, q1, q2, k, a, b, c, d);
%         error2= norm(g_xk1)
%         error=norm(xk1);
%         Error = [Error;error];
        if norm(xk1 - xk) < tol_outer
            break;
        end
        xk = xk1;
        
        X = [X xk];
        F = [F;f_eval_only(xk, q1, q2, k, a, b, c, d)];
    end

    time = toc;
%     fprintf('PPM Converged solution: x = [%.4f, %.4f]\n', xk(1), xk(2));
    
end

function x_opt = newton_ppm(x0, xk, lambda, q1, q2, k, a, b, c, d, max_iter, tol)
x = x0;
epsilon = 1e-6;

for iter = 1:max_iter
    r = norm(x);
    if r < epsilon
        warning('Near origin — terminating');
        break;
    end
    
%     params - structure with fields: a1, b1, c1, d1, a2, b2, c2, d2, q1, q2, k
%     params.a1 = a1;

    grad_f_sub = grad_f(x, q1, q2, k, a, b, c, d);
%     Hess_f = eye(2);  % 占位符：可选地替换为精确Hessian
    Hess_f = hessian_f(x, q1, q2, k, a, b, c, d);

    grad_F = grad_f_sub + (1 / lambda) * (x - xk);
    Hess_F = Hess_f + (1 / lambda) * eye(2);
  
    if norm(grad_F) < tol
        break;
    end

    p = - Hess_F \ grad_F;
    alpha = 1.0;
    beta = 0.5;
    sigma = 1e-4;
    %% Line search in semismooth newton
%     while true
%         x_new = x + alpha * p;
%         if norm(x_new) < epsilon
%             alpha = alpha * beta;
%             continue;
%         end
%         if F_eval(x_new, xk, lambda, q1, q2, k, a, b, c, d) <= ...
%                 F_eval(x, xk, lambda, q1, q2, k, a, b, c, d) + sigma * alpha * grad_F' * p
%             break;
%         end
%         alpha = alpha * beta;
%     end
    %%
    x = x + alpha * p;
end
x_opt = x;
end

% function J = Jacobian_u(x)
% r = norm(x);
% I = eye(2);
% J = (I * r - (x * x')) / r^3;
% end

% function val = F_eval(x, xk, lambda, q1, q2, k, a, b, c, d)
% r = norm(x);
% if r < 1e-8
%     val = Inf;
%     return;
% end
% u = x / r;
% r2 = r^2;
% val1 = q1 * r2;
% val2 = q2 * r2 - k;
% f1 = max(val1, val2);
% sin2 = sin(b .* u(1)).^2;
% cos2 = cos(d .* u(2)).^2;
% f2 = (1/(4*length(a))) * sum(a .* sin2 + c .* cos2) + 1;
% f = f1 * f2;
% val = f + (1 / (2 * lambda)) * norm(x - xk)^2;
% end

