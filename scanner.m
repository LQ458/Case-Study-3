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

x_centers = ((1:p)-0.5)/p % -0.5 to get to center, div by p bc it's frome 0-1
y_centers = 1- ((1:p)-0.5)/p; % start at top move downward

[X_grid, Y_grid] = meshgrid(x_centers, y_centers);

P = [X_grid(:), Y_grid(:)];

positions = ((1:q)' - 0.5)/q; %this avoids one corner on every side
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


U = D - Q;


%finding r, r = (u'p - u's)/(u'u), r is the scalar factor

path_length_squared = sum(U.^2, 2); %denominator, Ux^2 + Uy^2

%numerator
direction_dot_pixel = U * P'; % u'p
direction_dot_source = sum(U.*Q, 2); %

%indivudal entries division ./
r = (direction_dot_pixel-direction_dot_source)./ path_length_squared; 

r = min(1, max(0, r)); %max(0, r)replace neg value with 0, min replace values >1 with 1.


closest_x = Q(:,1) + r.* U(:,1); % c = s + ru
closest_y = Q(:,2) + r.* U(:, 2); 

dx = P(:, 1)' - closest_x;
dy = P(:, 2)' - closest_y;

distanced_squared = dx.^2 + dy.^2; %sq every entry

A = exp(-distanced_squared/(2*w^2)); 

size(A)
min(A(:))
max(A(:))
all(isfinite(A(:)))

expected = exp(-(1/96)^2 / (2*w^2));
actual = A(1,1);

[expected, actual]
abs(expected - actual)
