function [ output_args ] = plot_f_complexity_new(F_ppm,F_pn,iter_ppm)
% function [] = plot_f_complexity(F_ppm,F_pn,iter_ppm)
%% PLOTLINEAR:
%   This file to plot the complexity of the function values sequence

c=1.2;
% 假设你已经有了误差数据：
n = 1:iter_ppm; % 迭代次数
% n_sn = 1:max([1000 iter_ppm]);
n_sn = 1:10000;
n_sn_new = 1:100;
err_ista = 1./n_sn;             % O(1/n)
err_fista = 1./(n_sn.^2);    % O(1/n^2)
% err_yours = 1e-1 * 0.9.^n;  % 线性收敛 O(c^n)
err_linear = 1./(c.^n_sn_new);


err_ppm = F_ppm(1:iter_ppm);  % Proximal point method
% err_pn = F_pn(1:max([1000 iter_ppm])); % semismooth newtoon
err_pn = F_pn(1:10000); % semismooth newtoon

% semilogy(n_sn, err_ista, 'b', 'LineWidth', 2); hold on;
% semilogy(n_sn, err_fista, 'g', 'LineWidth', 2); hold on;
% semilogy(n, err_ppm, 'r', 'LineWidth', 2); hold on;
% semilogy(n_sn, err_pn, 'y', 'LineWidth', 2); hold on;

loglog(n_sn, err_ista, 'b-', 'LineWidth', 2); hold on;
loglog(n_sn, err_fista, 'g--', 'LineWidth', 2); hold on;
loglog(n, err_ppm, 'r:', 'LineWidth', 2); hold on;
loglog(n_sn, err_pn, 'k-.', 'LineWidth', 2); hold on;
loglog(n_sn_new, err_linear, 'm--', 'LineWidth', 2); hold on;


legend('O(1/n)', 'O(1/n^2)', 'PPA','SSN', 'Location', 'northeast','O(1/1.2^n)');
xlabel('Iteration');
ylabel('Error / f(x) - f^*');
title('Performance of fucntion values');
% grid on;

end


