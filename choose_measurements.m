function S = choose_measurements(A, m)
% pick m rows of A that add the most new information (greedy gram-schmidt)
assert(m <= size(A, 1), 'm is larger than the number of candidate rows');

s = sum(A, 2); % strength of each beam, A*1
ok = s >= 0.5*median(s); % skip weak beams that barely enter the image
if nnz(ok) < m
    ok = true(size(s)); % not enough strong beams, allow all
end

B = A ./ vecnorm(A, 2, 1); % every pixel counts equally
B(isnan(B)) = 0; % pixels that no beam sees
B = B ./ vecnorm(B, 2, 2); % every beam has length 1
B(isnan(B)) = 0;

S = zeros(1, m);
for k = 1:m
    r = vecnorm(B, 2, 2); % part of each beam not explained by the chosen beams
    r(~ok) = -Inf;
    r(S(1:k-1)) = -Inf; % never pick a beam twice
    [~, i] = max(r);
    S(k) = i;
    if norm(B(i, :)) > 0
        u = B(i, :)'/norm(B(i, :)); % new direction
        B = B - (B*u)*u'; % remove it from every beam
    end
end

end
