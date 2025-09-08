function [x_direct,time_direct, f_direct]=ga_solver()
% q1 = 1; q2 = 2.5; k = 1;
% N = 10;
% rng(1);
% a = rand(N,1)*20;
% b = (rand(N,1)-0.5)*50;
% c = rand(N,1)*20;
% d = (rand(N,1)-0.5)*50;
tic;
    
global q1;  global  q2; global k;  global N;
global a; global b; global c;  global d;

opts = gaoptimset( ...
'PopulationSize', 100, ...
'Generations', 200, ...
'Display', 'off', ...
'UseParallel', false, ...
'TolFun', 1e-6);

tic;
obj_direct = @(x) original_objective(x, q1, q2, k, a, b, c, d);
[x_direct, f_direct] = ga(obj_direct, 2, [], [], [], [], [-10, -10], [10, 10], [], opts);
time_direct = toc;


end
