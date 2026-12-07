% Part III: anomalies (D.1)
clear;
clc;
close all;
if ~isfolder('figures')
    mkdir('figures'); % saved figures for the report
end
rng(2); % same noise every run

% test add_anomaly: center of pixel (2,2) with r = 1 keeps it and its 4 neighbors
Xt = add_anomaly(zeros(4), [0.375 0.625], 1, 0.5)
assert(isequal(Xt, 0.5*[0 1 0 0; 1 1 1 0; 0 1 0 0; 0 0 0 0]));

% clinical scanner and phantom
p = 64;
n = p^2;
A = build_scanner(p, 32, 0.75, true);
X0 = make_phantom(p, 'shepp');
x0 = X0(:);
nu = 0.01;
load('results_part2.mat', 'lam_best_clinical'); % best lambda from E3, run part2 first

% test detectability: one-pixel anomaly has CR = R_jj
jpix = 40 + 21*p; % pixel (40,22), brain tissue
delta1 = zeros(n, 1);
delta1(jpix) = 0.1;
bg1 = abs(X0 - 0.2) < 1e-9; % brain tissue
lam = 1;
Rj = reg_recon(A, full(A(:, jpix)), lam); % column j of R
CR1 = detectability(A, lam, delta1, nu, bg1);
[CR1, Rj(jpix)]
assert(abs(CR1 - Rj(jpix)) < 1e-10);

% E5: finding it, r = 3, a = 0.1
c5 = [0.35 0.30]; % whole disk is brain tissue (0.2)
r = 3;
a = 0.1;
X1 = add_anomaly(X0, c5, r, a);
x1 = X1(:);
delta = x1 - x0;
near = add_anomaly(zeros(p), c5, 3*r, 1) > 0; % pixels within 3r of the anomaly
bgmask = abs(X0 - 0.2) < 1e-9 & ~near; % background: brain tissue away from the anomaly

y1 = measure(A, x1, nu);
xh = reg_recon(A, y1, lam_best_clinical);
Rdelta = reg_recon(A, A*delta, lam_best_clinical);
figure('Position', [100 100 1000 330]);
subplot(1, 3, 1);
imagesc(X1, [0 1]);
axis image off;
title('x_1 = x_0 + \delta');
subplot(1, 3, 2);
imagesc(reshape(xh, p, p), [0 1]);
axis image off;
title(sprintf('reconstruction, \\lambda = %g', lam_best_clinical));
subplot(1, 3, 3);
imagesc(reshape(Rdelta, p, p));
axis image off;
colorbar;
title('R\delta (anomaly alone)');
colormap gray;
exportgraphics(gcf, 'figures/d_e5_anomaly.png');

lams = [0.1 1 10 100 1000];
fprintf('\nE5 lambda, CR, sigma_bg, CNR, image rel. err\n');
for lam = lams
    [CR, sig, CNR] = detectability(A, lam, delta, nu, bgmask);
    img_err = norm(reg_recon(A, y1, lam) - x1)/norm(x1);
    fprintf('%g %.4f %.5f %.2f %.4f\n', lam, CR, sig, CNR, img_err);
end

% E6: how small, how subtle, lambda = 10
lam = 10;
rs = [1 2 3 5];
as = [0.05 0.1 0.2];
wnames = {'sharp', 'blurry'};
for s = 1:2
    if s == 1
        As = A;
    else
        As = build_scanner(p, 32, 3, true);
    end
    fprintf('\nE6 %s w: r, a, CR, sigma_bg, CNR\n', wnames{s});
    best = [];
    for r = rs
        near = add_anomaly(zeros(p), c5, 3*r, 1) > 0;
        bg = abs(X0 - 0.2) < 1e-9 & ~near;
        for a = as
            d = reshape(add_anomaly(X0, c5, r, a) - X0, [], 1);
            [CR, sig, CNR] = detectability(As, lam, d, nu, bg);
            fprintf('%d %.2f %.4f %.5f %.2f\n', r, a, CR, sig, CNR);
            if CNR >= 4 && isempty(best)
                best = [r a]; % first hit is the smallest r, then the faintest a
            end
        end
    end
    if isempty(best)
        disp('no anomaly reached CNR >= 4');
    else
        fprintf('smallest, faintest with CNR >= 4: r = %d, a = %.2f\n', best);
    end
end
