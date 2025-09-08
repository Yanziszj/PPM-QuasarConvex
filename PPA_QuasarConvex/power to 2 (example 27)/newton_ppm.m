function x_opt = newton_ppm(x0, xk, lambda, q1, q2, k, a, b, c, d, max_iter, tol)
% Newton method for minimizing F(x) = f(x) + (1/(2*lambda)) * norm(x - xk)^2
% where f(x) = f1(norm(x)) * f2(x / norm(x))
% Inputs:
%   x0: initial point (2x1)
%   xk: proximal center (2x1)
%   lambda: proximal parameter
%   q1, q2, k: parameters in f1
%   a,b,c,d: vectors (Nx1) for f2
%   max_iter: max number of iterations
%   tol: tolerance for gradient norm

x = x0;
epsilon = 1e-8;  % to avoid division by zero

for iter = 1:max_iter
    r = norm(x);
    if r < epsilon
        warning('Near origin ¡ª terminating');
        break;
    end
    u = x / r;

    % === f1 and its derivative ===
    r2 = r^2;
    val1 = q1 * r2;
    val2 = q2 * r2 - k;
    if val1 > val2
        f1 = val1;
        df1 = 2 * q1 * r;
        d2f1 = 2 * q1;
    else
        f1 = val2;
        df1 = 2 * q2 * r;
        d2f1 = 2 * q2;
    end

    % === f2 and its gradient and Hessian ===
    N = length(a);
    u1 = u(1); u2 = u(2);

    sin2 = sin(b .* u1).^2;
    cos2 = cos(d .* u2).^2;
    f2 = (1/(4*N)) * sum(a .* sin2 + c .* cos2) + 1;

    df2_du1 = (1/(4*N)) * sum(a .* sin(2 * b .* u1) .* b);
    df2_du2 = -(1/(4*N)) * sum(c .* sin(2 * d .* u2) .* d);
    df2 = [df2_du1; df2_du2];

    % Chain rule to get grad f(x)
    grad_f = (df1 * f2) * (x / r) + f1 * (Jacobian_u(x) * df2);

    % Hessian of f(x): manually compute or approximate
    % For simplicity, use identity regularization here
    Hess_f = eye(2);  % Placeholder; use proper Hessian if needed

    % Gradient and Hessian of F(x)
    grad_F = grad_f + (1 / lambda) * (x - xk);
    Hess_F = Hess_f + (1 / lambda) * eye(2);

    % Check convergence
    if norm(grad_F) < tol
        fprintf('Converged in %d steps.\n', iter);
        break;
    end

    % Newton step with backtracking line search
    p = - Hess_F \ grad_F;
    alpha = 1.0;
    beta = 0.5;
    sigma = 1e-4;
    while true
        x_new = x + alpha * p;
        if norm(x_new) < epsilon
            alpha = alpha * beta;
            continue;
        end
        if F_eval(x_new, xk, lambda, q1, q2, k, a, b, c, d) <= ...
                F_eval(x, xk, lambda, q1, q2, k, a, b, c, d) + sigma * alpha * grad_F' * p
            break;
        end
        alpha = alpha * beta;
    end
    x = x + alpha * p;
end

x_opt = x;
end

% ===== Helper functions =====

function J = Jacobian_u(x)
% Jacobian of u = x / norm(x)
r = norm(x);
I = eye(2);
J = (I * r - (x * x')) / r^3;
end

function val = F_eval(x, xk, lambda, q1, q2, k, a, b, c, d)
r = norm(x);
if r < 1e-8
    val = Inf;
    return;
end
u = x / r;
r2 = r^2;
val1 = q1 * r2;
val2 = q2 * r2 - k;
f1 = max(val1, val2);

sin2 = sin(b .* u(1)).^2;
cos2 = cos(d .* u(2)).^2;
f2 = (1/(4*length(a))) * sum(a .* sin2 + c .* cos2) + 1;

f = f1 * f2;
val = f + (1 / (2 * lambda)) * norm(x - xk)^2;
end
