function xh = reg_recon(A, y, lambda)

[m, n] = size(A);

if n <= m
    xh = (A'*A + lambda*eye(n)) \ (A'*y); % n x n system
else
    xh = A' * ((A*A' + lambda*eye(m)) \ y); % m x m system
end

end
