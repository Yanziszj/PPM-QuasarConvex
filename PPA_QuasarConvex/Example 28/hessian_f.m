function H = hessian_f(x, q1, q, k, a, b, c, d)
% r = norm(x);
% if r < 1e-8
%     H = 1e3 * eye(2);  % 防止除零
%     return;
% end
% u = x / r;
% N = length(a);
% u1 = u(1); u2 = u(2);
% 
% % === f1 and its derivatives ===
% r2 = r^2;
% val1 = q1 * r2;
% val2 = q2 * r2 - k;
% if val1 > val2
%     f1 = val1;
%     df1 = 2 * q1 * r;
%     d2f1 = 2 * q1;
% else
%     f1 = val2;
%     df1 = 2 * q2 * r;
%     d2f1 = 2 * q2;
% end
% 
% % === f2, grad and Hessian in u ===
% f2 = (1/(4*N)) * sum(a .* sin(b .* u1).^2 + c .* cos(d .* u2).^2) + 1;
% df2_du1 = (1/(4*N)) * sum(a .* sin(2 * b .* u1) .* b);
% df2_du2 = -(1/(4*N)) * sum(c .* sin(2 * d .* u2) .* d);
% df2 = [df2_du1; df2_du2];
% 
% d2f2_du1 = (1/(4*N)) * sum(2 * a .* cos(2 * b .* u1) .* b.^2);
% d2f2_du2 = -(1/(4*N)) * sum(2 * c .* cos(2 * d .* u2) .* d.^2);
% Hf2 = diag([d2f2_du1, d2f2_du2]);
% 
% % === Gradient of u(x): Jacobian ===
% I = eye(2);
% ux = (I - u * u') / r;  % 2x2 matrix
% 
% % === Hessian of u(x): third-order tensor contraction ===
% % We compute T(i,j,k) = d^2 u_i / dx_j dx_k and contract with df2(i)
% T = zeros(2,2,2);
% for i = 1:2
%     for j = 1:2
%         for k = 1:2
%             delta_ij = double(i == j);
%             delta_ik = double(i == k);
%             delta_jk = double(j == k);
%             T(i,j,k) = (-delta_ij * u(k) - delta_ik * u(j) + 3 * u(i) * u(j) * u(k)) / r^2;
%         end
%     end
% end
% 
% B = zeros(2,2);
% for j = 1:2
%     for k = 1:2
%         for i = 1:2
%             B(j,k) = B(j,k) + df2(i) * T(i,j,k);
%         end
%     end
% end
% B = df1 * B;
% 
% % === Hessian component A ===
% A = d2f1 * f2 * (x * x') / r^2 + df1 * f2 * (I / r - (x * x') / r^3);
% 
% % === Hessian component C ===
% C = f1 * (ux' * Hf2 * ux);
% 
% % === Total Hessian ===
% H = A + B + C;

% 全新版本的 Hessian 构造函数，用于 f(x) = f1(||x||) * f2(x / ||x||)

r = norm(x);
if r < 1e-8
    H = 1e6 * eye(2);  % 避免除零和方向不确定
    return;
end

u = x / r;
I = eye(2);

% === f1 和导数 ===
r_thresh = k / (q - 1);
if r >= r_thresh
    f1 = r;
    df1 = 1;
else
    f1 = q * r - k;
    df1 = q;
end
d2f1 = 0;  % 分段线性，二阶导恒为 0

% === f2 及其导数 ===
N = length(a);
u1 = u(1); u2 = u(2);

% f2
f2 = (1 / (4 * N)) * sum(a .* sin(b .* u1).^2 + c .* cos(d .* u2).^2) + 1;

% grad_u f2
df2_du1 = (1/(4*N)) * sum(a .* sin(2 * b .* u1) .* b);
df2_du2 = -(1/(4*N)) * sum(c .* sin(2 * d .* u2) .* d);
grad_u = [df2_du1; df2_du2];  % 2x1

% Hessian wrt u
d2f2_du1 = (1/(4*N)) * sum(a .* cos(2 * b .* u1) .* (2 * b.^2));
d2f2_du2 = -(1/(4*N)) * sum(c .* cos(2 * d .* u2) .* (2 * d.^2));
H_u = diag([d2f2_du1, d2f2_du2]);  % 2x2

% === ?u = ?u/?x ===
J_u = (I - u * u') / r;

% === ??u = ??u/?x?，作用在 grad_u 上，记作 M
% M = d/dr (J_u) ? grad_u = -(I - 3 uu?)/r? ? grad_u
M = (-(I - 3 * (u * u')) / r^2) * grad_u;  % 2x1

% === 三个构造项 ===

% (1) df1 * f2 * Hessian of r: ??r = (I - xx?/r?) / r
term1 = df1 * f2 * (I / r - (x * x') / r^3);  % 2x2

% (2) f1 * J?? H_u J?
term2 = f1 * (J_u' * H_u * J_u);  % 2x2

% (3) f1 * M (1x2) => 外积形式
term3 = f1 * (M * ones(1, 2));  % 2x2，扩展列复制

% === Hessian 合并 ===
H = term1 + term2 + term3;
end
