function J = Jacobian_u(x)
% Jacobian of u = x / norm(x)
r = norm(x);
I = eye(2);
J = (I * r - (x * x')) / r^3;
end