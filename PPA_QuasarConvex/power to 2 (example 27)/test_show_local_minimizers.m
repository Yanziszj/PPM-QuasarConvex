clc;clear;

x = logspace(1, 5, 100);  % x 从 10^1 到 10^5，100 个点
y = sin(log10(x));        % 随便一个函数
semilogx(x, y)            % x轴用对数刻度作图
xlabel('x (log scale)')
ylabel('y')
grid on