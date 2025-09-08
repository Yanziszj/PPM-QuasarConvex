function [ output_args ] = plot_xk_linear(X_ppm,X_pn,iter_ppm,iter_pn)
%% PLOTLINEAR:
%   This file to plot the complexity of the function values sequence
% iter_ppm = 100;

max_plot =100;

c1=1.05;
c2=1.1;

% col_norms_ppm = vecnorm(X_ppm);
col_norms_ppm = sqrt(sum(X_ppm.^2, 1));
% col_norms_pn = vecnorm(X_pn);
col_norms_pn = sqrt(sum(X_pn.^2, 1));

% 假设你已经有了误差数据：
n = 1:iter_ppm; % 迭代次数
n_sn = 1:max([max_plot iter_ppm]);
% n_sn = 1:max_plot;



err_ista = 1./(c1.^n_sn);             % O(1/n)
err_fista = 1./(c2.^n_sn);    % O(1/n^2)
% err_yours = 1e-1 * 0.9.^n;  % 线性收敛 O(c^n)

err_ppm = col_norms_ppm(1:iter_ppm);  % Proximal point method
err_pn = col_norms_pn(1:max([max_plot iter_ppm])); % semismooth newtoon

semilogy(n_sn, err_ista, 'b', 'LineWidth', 2); hold on;
% semilogy(n_sn, err_fista, 'g', 'LineWidth', 2); hold on;
semilogy(n, err_ppm, 'r', 'LineWidth', 2); hold on;
semilogy(n_sn, err_pn, 'k', 'LineWidth', 2); hold on;

% loglog(n_sn, err_ista, 'b', 'LineWidth', 2); hold on;
% loglog(n_sn, err_fista, 'g', 'LineWidth', 2); hold on;
% loglog(n, err_ppm, 'r', 'LineWidth', 2); hold on;
% loglog(n_sn, err_pn, 'k', 'LineWidth', 2); hold on;

legend('O(1/1.05^n)', 'PPA','SSN', 'Location', 'southwest');
xlabel('Iteration');
ylabel('Error / |xk - x^*|');
title('Performance of distance to solution');
% grid on;

end

