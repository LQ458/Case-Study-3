% Part III: anomalies (D.1) and missing data (D.2)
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
q = 32;
n = p^2;
[A, P, ia, ib] = build_scanner(p, q, 0.75, true);
X0 = make_phantom(p, 'shepp');
x0 = X0(:);
nu = 0.01;
lam_best = 10; % best lambda for clinical sharp in E3 (part2)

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
xh = reg_recon(A, y1, lam_best);
Rdelta = reg_recon(A, A*delta, lam_best);
[Rmax, kmax] = max(Rdelta);
fprintf('E5: max of R*delta / a = %.3f at %.1f px from the disk center\n', Rmax/a, p*norm(P(kmax, :) - c5));
figure('Position', [100 100 1000 330]);
subplot(1, 3, 1);
imagesc(X1, [0 1]);
axis image off;
title('x_1 = x_0 + \delta');
subplot(1, 3, 2);
imagesc(reshape(xh, p, p), [0 1]);
axis image off;
title(sprintf('reconstruction, \\lambda = %g', lam_best));
subplot(1, 3, 3);
imagesc(reshape(Rdelta, p, p));
axis image off;
colorbar;
title('R\delta (anomaly alone)');
colormap gray;
exportgraphics(gcf, 'figures/d_e5_anomaly.png');
snapnow; % put this figure in the published output now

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
        As = build_scanner(p, q, 3, true);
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

% missing data scenarios, clinical sharp, lambda = 1
side_a = ceil(ia/q); % side of each source: 1 top, 2 right, 3 bottom, 4 left
side_b = ceil(ib/q); % side of each detector
K_full = true(size(A, 1), 1);
K_M2 = side_a ~= 1 & side_b ~= 1; % M2: top side blocked
K_M3 = ismember(side_a, [3 4]) & ismember(side_b, [3 4]); % M3: only bottom and left
lam = 1;
[y, ~] = measure(A, x0, nu);

% E7: what is lost
Ks = {K_full, K_M2, K_M3};
Knames = {'full', 'M2: top blocked', 'M3: bottom/left only'};
j_top = 4 + 31*p; % pixel (4,32), near the top side
j_bot = 61 + 31*p; % pixel (61,32), near the bottom side
rmaps = zeros(n, 3);
psfs = cell(1, 3);
fprintf('\nE7 scenario, |K|, rel. error\n');
for t = 1:3
    AK = A(Ks{t}, :);
    xh = reg_recon(AK, y(Ks{t}), lam);
    fprintf('%s %d %.4f\n', Knames{t}, nnz(Ks{t}), norm(xh - x0)/norm(x0));
    rmaps(:, t) = recoverability(AK, lam);
    psfs{t} = reg_recon(AK, full(AK(:, [j_top j_bot])), lam); % PSFs of the two pixels
end

figure('Position', [100 100 1000 900]);
for t = 1:3
    subplot(3, 3, (t - 1)*3 + 1);
    imagesc(reshape(rmaps(:, t), p, p), [0 1]); % common color scale
    axis image off;
    colorbar;
    title({Knames{t}, 'recoverability diag(R_K)'});
    subplot(3, 3, (t - 1)*3 + 2);
    imagesc(reshape(psfs{t}(:, 1), p, p));
    axis image off;
    colorbar;
    title({Knames{t}, 'PSF at pixel (4,32)'});
    subplot(3, 3, (t - 1)*3 + 3);
    imagesc(reshape(psfs{t}(:, 2), p, p));
    axis image off;
    colorbar;
    title({Knames{t}, 'PSF at pixel (61,32)'});
end
colormap gray;
exportgraphics(gcf, 'figures/d_e7_recoverability_psf.png');
snapnow;

% anomaly near the blocked side, middle, opposite side, M2 at lambda = 10
AK = A(K_M2, :);
locs = [0.5 0.87; 0.5 0.5; 0.5 0.12];
locnames = {'near top (blocked)', 'middle', 'near bottom'};
fprintf('\nE7 M2, lambda = 10: location, CR, CNR\n');
figure('Position', [100 100 1000 330]);
for t = 1:3
    d = reshape(add_anomaly(X0, locs(t, :), 3, 0.1) - X0, [], 1);
    near = add_anomaly(zeros(p), locs(t, :), 9, 1) > 0;
    bg = abs(X0 - 0.2) < 1e-9 & ~near;
    [CR, ~, CNR] = detectability(AK, 10, d, nu, bg);
    fprintf('%s %.4f %.2f\n', locnames{t}, CR, CNR);
    subplot(1, 3, t);
    imagesc(reshape(reg_recon(AK, AK*d, 10), p, p)); % R_K delta
    axis image off;
    colorbar;
    title({'R_K\delta, M2', locnames{t}});
end
colormap gray;
exportgraphics(gcf, 'figures/d_e7_m2_anomaly.png');
snapnow;

% E8: how much data, which data (M1 random dropout)
fs = [0 0.25 0.5 0.75 0.9];
Ksize = zeros(5, 3);
errs = zeros(5, 3);
for k = 1:5
    for t = 1:3 % 3 draws
        keep = randperm(size(A, 1), round((1 - fs(k))*size(A, 1))); % random surviving rows
        xh = reg_recon(A(keep, :), y(keep), lam);
        Ksize(k, t) = numel(keep);
        errs(k, t) = norm(xh - x0)/norm(x0);
    end
end
fprintf('\nE8 f, |K|, mean rel. error\n');
for k = 1:5
    fprintf('%.2f %d %.4f\n', fs(k), Ksize(k, 1), mean(errs(k, :)));
end

err_M2 = norm(reg_recon(A(K_M2, :), y(K_M2), lam) - x0)/norm(x0);
keep = randperm(size(A, 1), nnz(K_M2)); % M1 with the same |K| as M2
err_M1 = norm(reg_recon(A(keep, :), y(keep), lam) - x0)/norm(x0);
rmap_M1 = recoverability(A(keep, :), lam);
fprintf('\nsame |K| = %d: M1 error %.4f, M2 error %.4f\n', nnz(K_M2), err_M1, err_M2);

% overlaps: mean cos(theta) between surviving rows, from A_K A_K'
set_names = {'M1', 'M2'};
for t = 1:2
    if t == 1
        AK = A(keep, :);
    else
        AK = A(K_M2, :);
    end
    G = full(AK*AK');
    row_norms = sqrt(diag(G));
    C = G ./ (row_norms*row_norms'); % cos(theta_ik)
    mm = size(G, 1);
    fprintf('mean cos(theta), %s: %.4f\n', set_names{t}, (sum(C(:)) - mm)/(mm*(mm - 1)));
end

figure('Position', [100 100 1100 330]);
subplot(1, 3, 1);
plot(Ksize(:), errs(:), 'ko');
hold on;
plot(mean(Ksize, 2), mean(errs, 2), 'k-');
plot(nnz(K_M2), err_M2, 'rs', 'MarkerFaceColor', 'r');
xline(n, '--', '|K| = n', 'LabelVerticalAlignment', 'bottom');
xlabel('|K| (measurements kept)');
ylabel('relative error');
legend('M1 draws', 'M1 mean', 'M2', '', 'Location', 'east');
title('E8: error vs |K|');
subplot(1, 3, 2);
imagesc(reshape(rmap_M1, p, p), [0 1]);
axis image off;
colorbar;
title(sprintf('M1 recoverability, |K| = %d', nnz(K_M2)));
subplot(1, 3, 3);
imagesc(reshape(rmaps(:, 2), p, p), [0 1]);
axis image off;
colorbar;
title(sprintf('M2 recoverability, |K| = %d', nnz(K_M2)));
colormap gray;
exportgraphics(gcf, 'figures/d_e8_dropout.png');
snapnow;
