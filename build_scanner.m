function [A, P, ia, ib] = build_scanner(p, q, w_pixels, make_sparse)

x_centers = ((1:p)-0.5)/p;
y_centers = 1 - ((1:p)-0.5)/p; % start at top move downward
[X_grid, Y_grid] = meshgrid(x_centers, y_centers);
P = [X_grid(:), Y_grid(:)];

positions = ((1:q)' - 0.5)/q; % avoids corners

% detectors listed clockwise from the top-left corner, same order as Aref
dets = [positions, ones(q,1); % top, left to right
    ones(q,1), flipud(positions); % right, top to bottom
    flipud(positions), zeros(q,1); % bottom, right to left
    zeros(q,1), positions]; % left, bottom to top
side = [ones(q,1); 2*ones(q,1); 3*ones(q,1); 4*ones(q,1)]; % 1 top, 2 right, 3 bottom, 4 left

m = 6*q^2;
Q = zeros(m, 2); % sources
D = zeros(m, 2); % detectors
ia = zeros(m, 1); % detector number of each source
ib = zeros(m, 1); % detector number of each detector
k = 0;
for i = 1:4*q % every pair of detectors on different sides
    for j = i+1:4*q
        if side(i) ~= side(j)
            k = k + 1;
            Q(k, :) = dets(i, :);
            D(k, :) = dets(j, :);
            ia(k) = i;
            ib(k) = j;
        end
    end
end

A = make_forward(P, Q, D, w_pixels/p);

if make_sparse
    A(A < 1e-6) = 0; % clinical: drop tiny entries
    A = sparse(A);
end

end
