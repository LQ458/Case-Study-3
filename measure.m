function [y, v] = measure (A, x, nu)

y0 = A*x;
m = size(A, 1);

v = nu * norm(y0)/sqrt(m) * randn(m, 1);
y = y0 + v;

end
