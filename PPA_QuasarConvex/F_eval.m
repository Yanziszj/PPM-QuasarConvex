function val = F_eval(x, xk, lambda, q1, q2, k, a, b, c, d)
r = norm(x);
if r < 1e-8
    val = Inf;
    return;
end
u = x / r;
r2 = r^2;
val1 = q1 * r2;
val2 = q2 * r2 - k;
f1 = max(val1, val2);
sin2 = sin(b .* u(1)).^2;
cos2 = cos(d .* u(2)).^2;
f2 = (1/(4*length(a))) * sum(a .* sin2 + c .* cos2) + 1;
f = f1 * f2;
val = f + (1 / (2 * lambda)) * norm(x - xk)^2;
end

