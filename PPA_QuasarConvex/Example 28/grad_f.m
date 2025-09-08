function grad = grad_f(x, q1, q, k, a, b, c, d)
% % grad_f_eval 计算目标函数在点 x 处的梯度 ?f(x)
% % 输入:
% %   x ∈ ??
% %   参数 q1, q2, k 为标量；a, b, c, d 为 N×1 向量
% % 输出:
% %   grad ∈ ??，为 ?f(x)
% 
% r = norm(x);
% if r < 1e-8
%     grad = 1e3 * randn(2,1);  % 避免除0导致的数值不稳定
%     return;
% end
% 
% u = x / r;
% N = length(a);
% u1 = u(1); u2 = u(2);
% 
% % === f1(r) and f1'(r) ===
% r2 = r^2;
% val1 = q1 * r2;
% val2 = q2 * r2 - k;
% if val1 > val2
%     f1 = val1;
%     df1 = 2 * q1 * r;
% else
%     f1 = val2;
%     df1 = 2 * q2 * r;
% end
% 
% % === f2(u) and grad_u f2(u) ===
% f2 = (1/(4*N)) * sum(a .* sin(b .* u1).^2 + c .* cos(d .* u2).^2) + 1;
% df2_du1 = (1/(4*N)) * sum(a .* sin(2 * b .* u1) .* b);
% df2_du2 = -(1/(4*N)) * sum(c .* sin(2 * d .* u2) .* d);
% df2_du = [df2_du1; df2_du2];
% 
% % === ?u(x) = ?u/?x ∈ ?^{2×2} ===
% I = eye(2);
% J_u = (I - u * u') / r;
% 
% % === 总梯度 ===
% grad = df1 * f2 * (x / r) + f1 * (J_u' * df2_du);

r = norm(x);
% if r < 1e-8
%     grad = 1e3 * randn(2,1);
%     return;
% end
u = x / r;
r_thresh = k / (q - 1);
if r >= r_thresh
    df1 = 1;
    f1 = r;
else
    df1 = q;
    f1 = q * r - k;
end

N = length(a);
u1 = u(1); u2 = u(2);
f2 = (1/(4*N)) * sum(a .* sin(b .* u1).^2 + c .* cos(d .* u2).^2) + 1;
df2_du1 = (1/(4*N)) * sum(a .* sin(2 * b .* u1) .* b);
df2_du2 = -(1/(4*N)) * sum(c .* sin(2 * d .* u2) .* d);
df2_du = [df2_du1; df2_du2];

J_u = (eye(2) - u * u') / r;
grad = df1 * f2 * (x / r) + f1 * (J_u' * df2_du);

end
