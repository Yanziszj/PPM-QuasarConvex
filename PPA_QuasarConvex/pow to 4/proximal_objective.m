function val = proximal_objective(x, xk, lambda, q1, q2, k, a, b, c, d)
    x = x(:);  % very important

    if norm(x) < 1e-4
        val = 1e6;  % Avoid division by 0
        return;
    end

    r = norm(x);
    u = x / r;

    % f1 part
    f1_val = max(q1 * r^4, q2 * (r^4 - k));

    % f2 part
    s = 0;
    for i = 1:length(a)
        s = s + a(i) * sin(b(i)*u(1))^2 + c(i) * cos(d(i)*u(2))^2;
    end
%     f2_val = s / (4 * length(a)) + 1;
    f2_val = s + 1;

    % full objective
    val = f1_val * f2_val + (1/(2*lambda)) * norm(x - xk)^2;
end
