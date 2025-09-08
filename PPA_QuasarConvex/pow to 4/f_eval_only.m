function f = f_eval_only(x, q1, q2, k, a, b, c, d)
r = norm(x);
if r < 1e-9
%     f = Inf;
%     return;
    u = [0;0];
else
    u = x / r;
end
% u = x / r;
r2 = r^4;
val1 = q1 * r2;
val2 = q2 * r2 - k;
f1 = max(val1, val2);
sin2 = sin(b .* u(1)).^2;
cos2 = cos(d .* u(2)).^2;
f2 = (1/(4*length(a))) * sum(a .* sin2 + c .* cos2) + 1;
f = f1 * f2;
end
