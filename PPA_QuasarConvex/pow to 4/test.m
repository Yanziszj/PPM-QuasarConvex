%%
clc;
clear;

global q1;  global  q2; global k;  global  N;
global a; global b; global c;  global d;

k = 1;
N = 10;


max_experiment =50;
max_iter = 5000;
tol = 1e-6;
lambda = 0.05;

Time = zeros(max_experiment,3);
F = zeros(max_experiment,4);
Iter = zeros(max_experiment,3);


for i=1:max_experiment
    rng(i);
    q1 = rand()*10;
    q2 = rand()*5+q1;

%     rng(1);
    a = rand(N,1)*20;
    b = (rand(N,1)-0.5)*50;
    c = rand(N,1)*20;
    d = (rand(N,1)-0.5)*50;


    x0 = (rand(2,1)-0.5)*5;

    [x_ppm, time_ppm, iter_ppm]=ppm_main(x0,max_iter,tol,lambda);
    [x_pn, time_pn, iter_pn]=pure_newton(x0,max_iter,tol);
    [x_ga,time_ga,f_ga] = ga_solver();

    f_ppm = f_eval_only(x_ppm, q1, q2, k, a, b, c, d);
    f_pn = f_eval_only(x_pn, q1, q2, k, a, b, c, d);
    f_ga = f_eval_only(x_ga, q1, q2, k, a, b, c, d);
    f_optimal = f_eval_only([0;0], q1, q2, k, a, b, c, d);
    
    Time(i,1) = time_ppm;
    Time(i,2) = time_pn;
%     Time(i,3) = time_ga;
    
    F(i,1) = f_ppm;
    F(i,2) = f_pn;
    F(i,3) = f_ga;
    F(i,4) = f_optimal;
    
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


