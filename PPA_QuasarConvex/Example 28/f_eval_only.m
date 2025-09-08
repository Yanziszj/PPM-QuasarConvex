function f = f_eval_only(x, q1, q, k, a, b, c, d)
% r = norm(x);
% if r < 1e-8
%     f = Inf;
%     return;
% end
% u = x / r;
% r2 = r^2;
% val1 = q1 * r2;
% val2 = q2 * r2 - k;
% f1 = max(val1, val2);
% sin2 = sin(b .* u(1)).^2;
% cos2 = cos(d .* u(2)).^2;
% f2 = (1/(4*length(a))) * sum(a .* sin2 + c .* cos2) + 1;
% f = f1 * f2;
r = norm(x);
% if r < 1e-8
%     f = Inf;
%     return;
% end

if r < 1e-16
    f = 0;
    return;
else
    u = x / r;
end

% u = x / r;
% k=1
% r_thresh = k / (q - 1);
% if r >= r_thresh
%     f1 = r;
% else
%     f1 = q * r - k;
% end

f1 = max([r;q * r - k]);


N = length(a);
u1 = u(1); u2 = u(2);
f2 = (1/(4*N)) * sum(a .* sin(b .* u1).^2 + c .* cos(d .* u2).^2) + 1;

f = f1 * f2;
end
