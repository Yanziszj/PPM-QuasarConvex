function val = original_objective(x, q1, q2, k, a, b, c, d)
    x = x(:);
    if norm(x) < 1e-4
        val = 1e6;
        return;
    end
    r = norm(x);
    u = x / r;
    f1_val = max(q1 * r^2, q2 * (r^2 - k));
    s = 0;
    for i = 1:length(a)
        s = s + a(i) * sin(b(i)*u(1))^2 + c(i)*cos(d(i)*u(2))^2;
    end
%     f2_val = s / (4 * length(a)) + 1;
    f2_val = s  + 1;
    val = f1_val * f2_val;
end

