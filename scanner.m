clear;
clc;
close all;



% bench scanner
p = 16; % 16 pixels per side
q = 12;

n = p^2; %tot pixel
m = 6*q^2; %tot measurements

w_pixels = 0.8;

w = w_pixels/p;

x_centers = ((1:p)-0.5)/p; % -0.5 to get to center, div by p bc it's frome 0-1
y_centers = 1- ((1:p)-0.5)/p; % start at top move downward

[X_grid, Y_grid] = meshgrid(x_centers, y_centers);

P = [X_grid(:), Y_grid(:)];

positions = ((1:q)' - 0.5)/q; % evenly spaced positions, avoids corners

% detectors listed clockwise from the top-left corner, same order as Aref
dets = [positions, ones(q,1); % top, left to right
    ones(q,1), flipud(positions); % right, top to bottom
    flipud(positions), zeros(q,1); % bottom, right to left
    zeros(q,1), positions]; % left, bottom to top
side = [ones(q,1); 2*ones(q,1); 3*ones(q,1); 4*ones(q,1)]; % 1 top, 2 right, 3 bottom, 4 left

Q = zeros(m, 2); % sources
D = zeros(m, 2); % detectors
k = 0;
for i = 1:4*q % every pair of detectors on different sides
    for j = i+1:4*q
        if side(i) ~= side(j)
            k = k + 1;
            Q(k, :) = dets(i, :);
            D(k, :) = dets(j, :);
        end
    end
end


A = make_forward(P, Q, D, w);


size(A)
min(A(:))
max(A(:))
all(isfinite(A(:)))

expected = exp(-(1/96)^2 / (2*w^2)); % row 24: top detector 1 to bottom detector 1, vertical at x = 1/24
actual = A(24,1); % pixel 1 is at x = 1/32, distance 1/96
[expected, actual]
abs(expected - actual)

% full comparison with the course reference matrix, should be below 1e-8
if exist('Aref.mat', 'file')
    load('Aref.mat'); % gives the struct Aref
    norm(A - Aref.A, 'fro')
end


X = make_phantom(p, 'shepp');
x = X(:);

figure;
imagesc(X, [0, 1]);
colormap gray;
axis image;
colorbar;
title("Truth image: 16 x 16 phantom");

y0 = A*x;
[y, v] = measure (A, x, 0);
norm(y - y0);
norm(v)

nu = 0.01;
[y, v] = measure(A, x, nu);

noise_ratio = norm(v)/norm(y0);


%reconstruct x hat from noise free
xhat = (A'*A) \ (A' * y0); % using pseudoinverse
relative_error = norm(xhat - x)/norm(x)

%with noise
xhat = (A' *A)\ (A' *y);
relative_error = norm(xhat - x)/norm(x)
