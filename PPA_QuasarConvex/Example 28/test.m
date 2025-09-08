%%
clc;
clear;

global q1;  global  q2; global k;  global  N;
global a; global b; global c;  global d;

k = 2;
N = 2;
q1 = 1;

max_experiment =5;
max_iter =10000;
tol = 1e-9;
lambda = 0.05;

Time = zeros(max_experiment,3);
F = zeros(max_experiment,4);
Iter = zeros(max_experiment,3);


for i=1:max_experiment
    rng(i);
%     q1 = rand()*10;
%     q1 = 1;
    q2 = rand()*5+q1;
%         q2 = 2;
%     rng(1);
%     a = rand(N,1)*20;
%     b = (rand(N,1)-0.5)*50;
%     c = rand(N,1)*20;
%     d = (rand(N,1)-0.5)*50;
    a = 10+3*randn(N,1);
    b = 10*randn(N,1);
    c = 10+3*randn(N,1);
    d = 10*randn(N,1);

    x0 = (rand(2,1)-0.5)*10;

    [x_ppm,X_ppm, F_ppm,time_ppm, iter_ppm]=ppm_main(x0,max_iter,tol,lambda);
    [x_pn, X_pn,F_pn,time_pn, iter_pn]=pure_newton(x0,max_iter,tol);
    [x_ga,time_ga,f_ga] = ga_solver();

    f_ppm = f_eval_only(x_ppm, q1, q2, k, a, b, c, d);
    f_pn = f_eval_only(x_pn, q1, q2, k, a, b, c, d);
%     f_ga = f_eval_only(x_ga, q1, q2, k, a, b, c, d);
    f_optimal = f_eval_only([0;0], q1, q2, k, a, b, c, d);
    f_intial= f_eval_only(x0, q1, q2, k, a, b, c, d);
    
    Time(i,1) = time_ppm;
    Time(i,2) = time_pn;
%     Time(i,3) = time_ga;
    
    F(i,1) = f_ppm;
    F(i,2) = f_pn;
    F(i,3) = f_ga;
    F(i,4) = f_intial;
    
    Iter(i,1) = iter_ppm;
    Iter(i,2) = iter_pn;
%     Iter(i,3) = iter_ga;
    
end

x=[1:1:max_experiment];

figure(1);
plot(x,log(F(:,1)),'r--');
hold on;
plot(x,log(F(:,2)),'g--');
hold on;
% plot(x,log10(F(:,3)),'b--');
% hold on;
% plot(x,Iterations(3,:),'k--');
% hold on;

legend('PPM','Newton');
xlabel('Experiment');
ylabel('Optimal Value');
title('Performance of Function Value');


count_ppm = sum(F(:,1) < 1e-6);
count_pn = sum(F(:,2) < 1e-6);
count_ga = sum(F(:,3) < 1e-6);

% PerformanceProfile_time(F);

% figure(2);
% column_norms_ppm = sqrt(sum(X_ppm.^2,1));
% plot(column_norms_ppm);

median_PPM = median(F(:,1));
median_Newton=median(F(:,2));

figure(2);

% plot_f_complexity(F_ppm,F_pn,iter_ppm);
plot_f_complexity_new(F_ppm,F_pn,iter_ppm);

figure(3);

% plot_xk_linear(X_ppm,X_pn,iter_ppm,iter_pn);
plot_new(X_ppm,X_pn,iter_ppm,iter_pn);
