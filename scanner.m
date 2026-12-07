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
bottom = [positions, zeros(q,1)]; 
top = [positions, ones(q, 1)];
left = [zeros(q,1), positions];
right = [ones(q, 1), positions];

[a, b] = ndgrid(1:q, 1:q);
a = a(:); %1 2 3 1 2 3
b = b(:); %111 222 333

Q = [bottom(a, :); %bottom to the other three sides, b to t
    bottom(a, :); % b to l
    bottom(a, :); % b to r
    top(a, :); %top to left and right, t to l
    top(a, :); % t to r
    left(a, :)]; % l to r


D = [top(b, :);
    left(b, :);
    right(b, :);
    left(b, :);
    right(b, :);
    right(b, :)];


A = make_forward(P, Q, D, w);


size(A)
min(A(:))
max(A(:))
all(isfinite(A(:)))

expected = exp(-(1/96)^2 / (2*w^2));
actual = A(1,1);
[expected, actual]
abs(expected - actual)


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
