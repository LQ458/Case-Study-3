function X1 = add_anomaly(X0, c, r, a)

p = size(X0, 1);
x_centers = ((1:p)-0.5)/p;
y_centers = 1 - ((1:p)-0.5)/p;
[X_grid, Y_grid] = meshgrid(x_centers, y_centers);

dist_pixels = p*sqrt((X_grid - c(1)).^2 + (Y_grid - c(2)).^2); % distance to c, in pixels
X1 = X0 + a*(dist_pixels <= r); % add a inside the disk

end
