% Discussion Q1: data from a true w 30% larger than the w in the inverted A
clear;
clc;
close all;
if ~isfolder('figures')
    mkdir('figures'); % saved figures for the report
end
rng(3); % same noise every run

p = 64;
q = 32;
w_model = 0.75; % clinical sharp, the A we invert
A_model = build_scanner(p, q, w_model, true);
A_true = build_scanner(p, q, 1.3*w_model, true); % the scanner that made the data
X0 = make_phantom(p, 'shepp');
x0 = X0(:);
nu = 0.01;

[y_match, v_match] = measure(A_model, x0, nu); % data from the same A
[y_mis, v_mis] = measure(A_true, x0, nu); % data from the wider beams

lambdas = 10.^(-3:3);
err_match = zeros(1, 7);
err_mis = zeros(1, 7);
res_match = zeros(1, 7);
res_mis = zeros(1, 7);
for k = 1:7
    xh = reg_recon(A_model, y_match, lambdas(k));
    err_match(k) = norm(xh - x0)/norm(x0);
    res_match(k) = norm(A_model*xh - y_match)/norm(v_match); % residual / ||v||
    xh = reg_recon(A_model, y_mis, lambdas(k));
    err_mis(k) = norm(xh - x0)/norm(x0);
    res_mis(k) = norm(A_model*xh - y_mis)/norm(v_mis);
end

fprintf('Q1 lambda, error (same w), error (true w 30%% larger), residual/||v|| (same), residual/||v|| (larger)\n');
for k = 1:7
    fprintf('%g %.4f %.4f %.2f %.2f\n', lambdas(k), err_match(k), err_mis(k), res_match(k), res_mis(k));
end
[~, k1] = min(err_match);
[~, k2] = min(err_mis);
fprintf('best: same w lambda = %g (err %.4f), larger w lambda = %g (err %.4f)\n', ...
    lambdas(k1), err_match(k1), lambdas(k2), err_mis(k2));

figure('Position', [100 100 1100 350]);
subplot(1, 3, 1);
semilogx(lambdas, err_match, 'k-o', lambdas, err_mis, 'r-o');
xticks(lambdas);
xlabel('\lambda');
ylabel('relative error');
legend('same w', 'true w 30% larger', 'Location', 'north');
title('Q1: model mismatch');
subplot(1, 3, 2);
imagesc(reshape(reg_recon(A_model, y_match, lambdas(k1)), p, p), [0 1]);
axis image off;
title(sprintf('same w, \\lambda = %g', lambdas(k1)));
subplot(1, 3, 3);
imagesc(reshape(reg_recon(A_model, y_mis, lambdas(k2)), p, p), [0 1]);
axis image off;
title(sprintf('true w 30%% larger, \\lambda = %g', lambdas(k2)));
colormap gray;
exportgraphics(gcf, 'figures/q1_model_mismatch.png');
snapnow;
