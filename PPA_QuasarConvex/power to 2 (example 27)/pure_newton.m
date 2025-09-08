function [x,X,F,time,iter] = pure_newton(x0,max_iter,tol)
    % Newton method directly on f(x)
%     x = [1.2; -0.8]*100;
%     max_iter = 50;
%     tol = 1e-6;
%     lambda = 0.5;
x=x0;
tic;

global q1;  global  q2; global k;  global  N;
global a; global b; global c;  global d;

Error=[];
F=[];
F=[F;f_eval_only(x0, q1, q2, k, a, b, c, d)];
X=[];
X=[X x];

    for iter = 1:max_iter
        r = norm(x);
        if r < 1e-8
            break;
        end
        
        grad_f_sub = grad_f(x, q1, q2, k, a, b, c, d);
%         Hess_f = eye(2); % still placeholder
        Hess_f = hessian_f(x, q1, q2, k, a, b, c, d);
        if norm(grad_f_sub) < tol
%             if norm(grad_f) < tol
            break;
        end

%         p = - Hess_f \ grad_f;
        p = - Hess_f \ grad_f_sub;
        alpha = 1.0;
        beta = 0.5;
        sigma = 1e-4;
        %%
%         while true
%             x_new = x + alpha * p;
%             if norm(x_new) < 1e-8
%                 alpha = alpha * beta;
%                 continue;
%             end
%             if f_eval_only(x_new, q1, q2, k, a, b, c, d) <= ...
%                         f_eval_only(x, q1, q2, k, a, b, c, d) + sigma * alpha * grad_f_sub' * p
%                 break;
%             end
%             alpha = alpha * beta;
%         end
        %%
        x = x + alpha * p;
        F = [F;f_eval_only(x, q1, q2, k, a, b, c, d)];
        X = [X x];
    end

    time = toc;
%     fprintf('Pure Newton result: x = [%.4f, %.4f]\n', x(1), x(2));
    
    
end


