% 设置范围
x1 = linspace(-1, 1, 500);
x2 = linspace(-1, 1, 500);
[X1, X2] = meshgrid(x1, x2);

% 计算范数
R = sqrt(X1.^2 + X2.^2);

% 定义函数
F = R.^2 + sin(20 * R) + 0.1 * sin(30 * X1) + 0.1 * cos(25 * X2);

% 绘图
figure;
surf(X1, X2, F, 'EdgeColor', 'none');
xlabel('x_1');
ylabel('x_2');
zlabel('f(x)');
title('f(x) = ||x||^2 + sin(20||x||) + 0.1sin(30x_1) + 0.1cos(25x_2)');
colormap jet;
colorbar;
view(45, 30); % 视角调整
