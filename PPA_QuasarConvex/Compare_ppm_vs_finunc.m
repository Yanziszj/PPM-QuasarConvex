% function compare_ppm_vs_direct_ga()
clc;clear;
%% Parameter settings
lambda = 1;
max_iter = 20;
tol = 1e-6;
xk = [1.5; -0.5]*10^3;
q1 = 1; q2 = 1; k = 3;
N = 10;
rng(0);
a = rand(N,1)*20; b = rand(N,1);
c = rand(N,1)*20; d = rand(N,1);

Error_ppm =[]; 


% GA settings (for MATLAB R2015b)
opts = gaoptimset( ...
    'PopulationSize', 100, ...
    'Generations', 200, ...
    'Display', 'off', ...
    'UseParallel', false, ...
    'TolFun', 1e-6);

%% Method A: PPM iteration
fprintf('Running Proximal Point Method...\n');
tic;
for k_iter = 1:max_iter
    obj_fun = @(x) proximal_objective(x, xk, lambda, q1, q2, k, a, b, c, d);
    [x_next, ~] = ga(obj_fun, 2, [], [], [], [], [-10, -10], [10, 10], [], opts);
    x_next = x_next(:);
    error_ppm = norm(x_next - xk);
    if error_ppm < tol
        break;
    end
    xk = x_next;
    Error_ppm=[Error_ppm; error_ppm];
end



time_ppm = toc;
x_ppm = xk;
f_ppm = original_objective(x_ppm, q1, q2, k, a, b, c, d);
iter_ppm = k_iter;

%% Method B: directly minimize the original function via GA
fprintf('Running direct GA on original objective...\n');
tic;
obj_direct = @(x) original_objective(x, q1, q2, k, a, b, c, d);
[x_direct, f_direct] = ga(obj_direct, 2, [], [], [], [], [-10, -10], [10, 10], [], opts);
time_direct = toc;
x_direct = x_direct(:);

%% Error analysis
f_star = min(f_ppm, f_direct);
err_ppm = f_ppm - f_star;
err_direct = f_direct - f_star;
dist = norm(x_ppm - x_direct);

%% Print results
fprintf('\n==== Comparison Result ====\n');
fprintf('PPM solution:     x = [%.4f, %.4f], f = %.6f\n', x_ppm(1), x_ppm(2), f_ppm);
fprintf('Direct GA solution: x = [%.4f, %.4f], f = %.6f\n', x_direct(1), x_direct(2), f_direct);
fprintf('\n==== Performance Comparison ====\n');
fprintf('PPM time: %.4f seconds, iterations: %d, error: %.2e\n', time_ppm, iter_ppm, err_ppm);
fprintf('GA  time: %.4f seconds, error: %.2e\n', time_direct, err_direct);
fprintf('Distance between solutions: %.4e\n', dist);
% end


