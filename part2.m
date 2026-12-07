% Part II: inversion, noise, point-spread function
clear;
clc;
close all;
if ~isfolder('figures')
    mkdir('figures'); % saved figures for the report
end
rng(1); % same noise every run

% checkpoint: 2 x 2 image, rays = top row, bottom row, left column
Ack = [1 0 1 0; % top row = x1 + x3
    0 1 0 1; % bottom row = x2 + x4
    1 1 0 0]; % left column = x1 + x2
e1 = [1; 0; 0; 0];
disp('(a) A e1 =');
disp((Ack*e1)');

g = [1; -1; -1; 1];
disp('(b) A g =');
disp((Ack*g)'); % zero, columns are dependent

AAt_inv = [3 1 -2; 1 3 -2; -2 -2 4]/4; % given (AA')^-1
assert(norm(AAt_inv*(Ack*Ack') - eye(3)) < 1e-12);
Ap = Ack'*AAt_inv; % right inverse A'(AA')^-1
disp('(c) A^dagger =');
disp(Ap);
disp('A A^dagger =');
disp(Ack*Ap);
xhat = Ap*(Ack*e1);
disp('PSF at pixel 1:');
disp(reshape(xhat, 2, 2));
disp('A^dagger A ='); % not I
disp(Ap*Ack);

c = 0.7;
fprintf('(d) xhat''g = %g, ||xhat + c g||^2 = %.4f, ||xhat||^2 + c^2 ||g||^2 = %.4f\n', ...
    xhat'*g, norm(xhat + c*g)^2, norm(xhat)^2 + c^2*norm(g)^2);

lam = 1;
fprintf('(e) A''A g = [%s], so A''A has no inverse; det(A''A + I) = %g\n', ...
    num2str((Ack'*Ack*g)'), det(Ack'*Ack + lam*eye(4)));
fprintf('||(A''A + I)A'' - A''(AA'' + I)|| = %g\n', ...
    norm((Ack'*Ack + lam*eye(4))*Ack' - Ack'*(Ack*Ack' + lam*eye(3))));

AAtI_inv = [8 1 -3; 1 8 -3; -3 -3 9]/21; % given (AA' + I)^-1
assert(norm(AAtI_inv*(Ack*Ack' + eye(3)) - eye(3)) < 1e-12);
y = Ack*e1;
xlam = Ack'*AAtI_inv*y;
disp('(f) xhat_lambda, lambda = 1:');
disp(reshape(xlam, 2, 2));
fprintf('pseudo-inverse: ||A xhat - y|| = %.4f, ||xhat|| = %.4f\n', norm(Ack*xhat - y), norm(xhat));
fprintf('lambda = 1: ||A xhat - y|| = %.4f, ||xhat|| = %.4f\n', norm(Ack*xlam - y), norm(xlam));

% reg_recon tests on the bench scanner
[A, P] = build_scanner(16, 12, 0.8, false);
[m, n] = size(A);
X0 = make_phantom(16, 'shepp');
x0 = X0(:);
[y, ~] = measure(A, x0, 0.01);

% (i) tiny lambda vs (A'A)^-1 A'y and pinv
x_reg = reg_recon(A, y, 1e-10);
x_ls = (A'*A) \ (A'*y);
x_pinv = pinv(A)*y;
fprintf('(i) rel. diff to (A''A)^-1A''y = %.2e, to pinv = %.2e\n', ...
    norm(x_reg - x_ls)/norm(x_ls), norm(x_reg - x_pinv)/norm(x_pinv));

% (ii) both forms agree
xn = (A'*A + eye(n)) \ (A'*y); % n x n form
xm = A' * ((A*A' + eye(m)) \ y); % m x m form
fprintf('(ii) n-form vs m-form rel. diff = %.2e\n', norm(xn - xm)/norm(xn));

% (iii) column j of R formed explicitly
lam = 1;
R = (A'*A + lam*eye(n)) \ (A'*A);
j = 120;
fprintf('(iii) column %d of R diff = %.2e\n', j, norm(reg_recon(A, A(:, j), lam) - R(:, j)));

% (iv) checkpoint answers
fprintf('(iv) checkpoint PSF diff = %.2e, lambda = 1 diff = %.2e\n', ...
    norm(reg_recon(Ack, Ack*e1, 0) - xhat), norm(reg_recon(Ack, Ack*e1, 1) - xlam));

% (v) pinv vs reg_recon at p = 32
A32 = build_scanner(32, 24, 0.8, false);
X32 = make_phantom(32, 'shepp');
y32 = measure(A32, X32(:), 0.01);
tic;
x_p = pinv(A32)*y32;
t_pinv = toc;
tic;
x_r = reg_recon(A32, y32, 1e-10);
t_reg = toc;
fprintf('(v) p = 32: pinv %.2f s, reg_recon %.3f s, rel. diff %.1e\n', ...
    t_pinv, t_reg, norm(x_p - x_r)/norm(x_p));
disp('pinv does a full svd of the dense matrix; at p = 64 that is 6144 x 4096, reg_recon solves one 4096 x 4096 system');

% E1: perfect data, exact pseudo-inverse
A_blur = build_scanner(16, 12, 2, false);
wnames = {'sharp', 'blurry'};
for s = 1:2
    if s == 1
        As = A;
    else
        As = A_blur;
    end
    Ap = (As'*As) \ As'; % (A'A)^-1 A'
    xh = Ap*(As*x0);
    R = Ap*As;
    fprintf('E1 %s: rel. error = %.2e, max|R - I| = %.2e\n', ...
        wnames{s}, norm(xh - x0)/norm(x0), max(max(abs(R - eye(n)))));
end

% E2: noise and scattering, 20 draws
nus = [0.001 0.01 0.05];
fprintf('\nE2 w, nu, mean err, err/nu, rule of thumb\n');
for s = 1:2
    if s == 1
        As = A;
    else
        As = A_blur;
    end
    Ap = (As'*As) \ As';
    normAp = norm(Ap, 'fro');
    for nu = nus
        errs = zeros(20, 1);
        rule = zeros(20, 1);
        for t = 1:20
            [y, v] = measure(As, x0, nu);
            errs(t) = norm(Ap*y - x0)/norm(x0);
            rule(t) = sqrt(mean(v.^2))*normAp/norm(x0); % rms(v)*||A^dagger|| / ||x||
        end
        fprintf('%s %.3f %.4f %.2f %.4f\n', wnames{s}, nu, mean(errs), mean(errs)/nu, mean(rule));
    end
end

% one failed reconstruction
Ap = (A_blur'*A_blur) \ A_blur';
y = measure(A_blur, x0, 0.05);
figure;
subplot(1, 2, 1);
imagesc(X0, [0 1]);
axis image off;
title('truth');
subplot(1, 2, 2);
imagesc(reshape(Ap*y, 16, 16));
axis image off;
colorbar;
title('$A^\dagger y$, blurry $w$, $\nu = 0.05$', 'Interpreter', 'latex');
colormap gray;
exportgraphics(gcf, 'figures/c_e2_failed_recon.png');
snapnow; % put this figure in the published output now

% E3: sweep lambda at nu = 0.01, 5 draws
lambdas = 10.^(-3:3);
nu = 0.01;
names = {'bench sharp', 'clinical sharp', 'clinical blurry'};
files = {'c_e3_bench_sharp.png', 'c_e3_clinical_sharp.png', 'c_e3_clinical_blurry.png'};
ps = [16 64 64];
qs = [12 32 32];
ws = [0.8 0.75 3];
for c = 1:3
    p = ps(c);
    As = build_scanner(p, qs(c), ws(c), p == 64); % sparse for clinical
    Xp = make_phantom(p, 'shepp');
    x = Xp(:);
    y0 = As*x;
    V = zeros(size(As, 1), 5);
    for t = 1:5
        [~, V(:, t)] = measure(As, x, nu);
    end

    err = zeros(1, 7);
    blur = zeros(1, 7);
    noise = zeros(1, 7);
    resid = zeros(1, 7);
    for k = 1:7
        xb = reg_recon(As, y0, lambdas(k)); % exact data
        blur(k) = norm(xb - x)/norm(x);
        for t = 1:5
            xh = reg_recon(As, y0 + V(:, t), lambdas(k)); % noisy data
            err(k) = err(k) + norm(xh - x)/norm(x)/5;
            noise(k) = noise(k) + norm(xh - xb)/norm(x)/5; % A_lambda^dagger v by linearity
            resid(k) = resid(k) + norm(As*xh - (y0 + V(:, t)))/5;
        end
    end
    vnorm = mean(vecnorm(V));

    [~, kbest] = min(err);
    kdisc = find(resid <= 1.05*vnorm, 1, 'last'); % largest lambda with residual about ||v||
    fprintf('E3 %s: best lambda = %g (err %.3f), discrepancy lambda = %g (err %.3f)\n', ...
        names{c}, lambdas(kbest), err(kbest), lambdas(kdisc), err(kdisc));

    figure('Position', [100 100 1100 350]);
    subplot(1, 4, 1);
    semilogx(lambdas, err, 'k-o', lambdas, blur, 'b--', lambdas, noise, 'r--');
    hold on;
    xline(lambdas(kdisc), ':');
    xlabel('\lambda');
    ylabel('relative error');
    legend('total', 'blur', 'noise', 'discrepancy \lambda', 'Location', 'north');
    title(names{c});
    shown = [1, kbest, 7]; % too small, best, too large
    labels = {'too small', 'about right', 'too large'};
    for t = 1:3
        subplot(1, 4, t + 1);
        imagesc(reshape(reg_recon(As, y0 + V(:, 1), lambdas(shown(t))), p, p), [0 1]);
        axis image off;
        title(sprintf('%s, \\lambda = %g', labels{t}, lambdas(shown(t))));
    end
    colormap gray;
    exportgraphics(gcf, ['figures/' files{c}]);
    snapnow;
end

% test psf_stats on a 2 x 2 grid
Ptest = [0.25 0.75; 0.25 0.25; 0.75 0.75; 0.75 0.25]; % pixel centers, p = 2
[peak, spread] = psf_stats(eye(4), Ptest, 1:4) % perfect PSFs: peak 1, spread 0
assert(all(peak == 1) && all(spread == 0));
[peak, spread] = psf_stats([1; 1; 0; 0], Ptest, 1) % pixel 1 plus the pixel 1 px below: spread sqrt(0.5)
assert(peak == 1 && abs(spread - sqrt(0.5)) < 1e-12);

% E4: PSF atlas, clinical sharp
p = 64;
[Ac, Pc] = build_scanner(p, 32, 0.75, true);
J = [32 + 31*p, 32, 1]; % center (32,32), middle of left edge (32,1), top-left corner (1,1)
pix_names = {'center', 'mid-edge', 'corner'};
rows_shown = {24:40, 24:40, 1:17}; % 17 x 17 window around each pixel
cols_shown = {24:40, 1:17, 1:17};
lams = [0.1 1 10];
figure('Position', [100 100 800 750]);
fprintf('\nE4 lambda, pixel, peak R_jj, spread (px)\n');
for k = 1:3
    Rcols = reg_recon(Ac, full(Ac(:, J)), lams(k)); % PSFs = columns of R
    [peak, spread] = psf_stats(Rcols, Pc, J);
    for t = 1:3
        fprintf('%g %s %.3f %.2f\n', lams(k), pix_names{t}, peak(t), spread(t));
        subplot(3, 3, (k - 1)*3 + t);
        R_img = reshape(Rcols(:, t), p, p);
        imagesc(R_img(rows_shown{t}, cols_shown{t})); % zoom in around the pixel
        axis image off;
        colorbar;
        title(sprintf('%s, \\lambda = %g', pix_names{t}, lams(k)));
    end
end
colormap gray;
exportgraphics(gcf, 'figures/c_e4_psf_atlas.png');
