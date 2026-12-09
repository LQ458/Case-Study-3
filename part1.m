% Part I: forward problem
clear;
clc;
close all;
if ~isfolder('figures')
    mkdir('figures'); % saved figures for the report
end

% test make_forward by hand: ray (0,0.5) to (1,0.5), points on it, 0.1 above, 0.1 past the end
Ptest = [0.5 0.5; 0.5 0.6; 1.1 0.5];
wt = 0.1;
Atest = make_forward(Ptest, [0 0.5], [1 0.5], wt);
expected = exp(-[0 0.1 0.1].^2/(2*wt^2)); % last one uses the clamp tau = 1
[Atest; expected]
assert(norm(Atest - expected) < 1e-12);

% bench scanner, sharp w = 0.8 px
[A, P] = build_scanner(16, 12, 0.8, false);
size(A)

w = 0.8/16;
expected = exp(-(1/96)^2/(2*w^2)); % row 24: vertical ray at x = 1/24, pixel 1 at x = 1/32
[expected, A(24,1)]
assert(abs(A(24,1) - expected) < 1e-12);

% full comparison with the course reference matrix, should be below 1e-8
load('Aref.mat'); % gives the struct Aref
norm(A - Aref.A, 'fro')
assert(norm(A - Aref.A, 'fro') < 1e-8);

% test measure
X0 = make_phantom(16, 'shepp');
x0 = X0(:);
y0 = A*x0;
[y, v] = measure(A, x0, 0);
norm(y - y0) % exact data, should be 0
[y, v] = measure(A, x0, 0.01);
norm(v)/norm(y0) % should be about 0.01

% clinical sensitivity maps and coverage
p = 64;
[A_sharp, ~, ia, ib] = build_scanner(p, 32, 0.75, true);
A_blur = build_scanner(p, 32, 3, true);

% detectors are numbered clockwise: top 1-32, right 33-64, bottom 65-96, left 97-128
ray_pairs = [93 100; % short corner ray: bottom x = 3.5/32 to left y = 3.5/32
    16 81; % long center ray: top to bottom at x = 15.5/32
    33 97; % diagonal: right y = 31.5/32 to left y = 0.5/32
    49 81]; % right y = 15.5/32 to bottom x = 15.5/32
ray_names = {'short corner ray', 'long center ray', 'diagonal ray', 'bottom -> right'};
rows = zeros(4, 1);
for t = 1:4
    rows(t) = find(ia == ray_pairs(t, 1) & ib == ray_pairs(t, 2)); % row of A for this ray
end

wnames = {'sharp w = 0.75 px', 'blurry w = 3 px'};
figure('Position', [100 100 1200 550]);
for s = 1:2
    if s == 1
        As = A_sharp;
    else
        As = A_blur;
    end
    for t = 1:4
        subplot(2, 5, (s - 1)*5 + t);
        imagesc(reshape(full(As(rows(t), :)), p, p), [0 1]); % row of A as an image
        axis image off;
        title({ray_names{t}, wnames{s}});
    end
    subplot(2, 5, (s - 1)*5 + 5);
    coverage = reshape(full(As'*ones(size(As, 1), 1)), p, p); % A'1 as an image
    imagesc(coverage);
    axis image off;
    colorbar;
    title({'coverage A^T1', wnames{s}});
    fprintf('coverage %s: center %.0f, corner %.0f, min %.0f, max %.0f\n', ...
        wnames{s}, coverage(32, 32), coverage(1, 1), min(coverage(:)), max(coverage(:)));
end
colormap gray;
exportgraphics(gcf, 'figures/b3_sensitivity_coverage.png');
snapnow; % put this figure in the published output now

% bench point-source responses A e_j
p = 16;
j_center = 8 + 7*p; % pixel (8,8)
j_corner = 1; % pixel (1,1)
A_bench_blur = build_scanner(16, 12, 2, false);
figure('Position', [100 100 1200 600]);
subplot(2, 1, 1);
plot(A(:, j_center), '-');
hold on;
plot(A_bench_blur(:, j_center), '--');
xlabel('measurement i');
ylabel('A_{ij}');
legend('sharp w = 0.8 px', 'blurry w = 2 px');
title('A e_j, center pixel (8,8)');
subplot(2, 1, 2);
plot(A(:, j_corner), '-');
hold on;
plot(A_bench_blur(:, j_corner), '--');
xlabel('measurement i');
ylabel('A_{ij}');
legend('sharp w = 0.8 px', 'blurry w = 2 px');
title('A e_j, corner pixel (1,1)');
exportgraphics(gcf, 'figures/b3_point_source.png');
snapnow;
fprintf('beams with A_ij > 0.1, sharp: center %d, corner %d\n', ...
    nnz(A(:, j_center) > 0.1), nnz(A(:, j_corner) > 0.1));
fprintf('beams with A_ij > 0.1, blurry: center %d, corner %d\n', ...
    nnz(A_bench_blur(:, j_center) > 0.1), nnz(A_bench_blur(:, j_corner) > 0.1));

% bench mean cos(theta) from AA'
bench_names = {'sharp w = 0.8 px', 'blurry w = 2 px'};
figure('Position', [100 100 900 420]);
for s = 1:2
    if s == 1
        As = A;
    else
        As = A_bench_blur;
    end
    G = As*As'; % G(i,k) = a_i' a_k
    row_norms = sqrt(diag(G)); % ||a_i||
    C = G ./ (row_norms*row_norms'); % cos(theta_ik)
    mm = size(As, 1);
    mean_cos = (sum(C(:)) - mm)/(mm*(mm - 1)); % drop the diagonal of ones
    fprintf('bench %s: mean cos(theta) = %.4f\n', bench_names{s}, mean_cos);
    a1 = As(:, 8 + 7*16); % column of pixel (8,8)
    a2 = As(:, 8 + 8*16); % column of its neighbour (8,9)
    fprintf('bench %s: cos between columns of pixels (8,8) and (8,9) = %.3f\n', ...
        bench_names{s}, a1'*a2/(norm(a1)*norm(a2)));
    subplot(1, 2, s);
    imagesc(C, [0 1]); % overlap of every pair of beams
    axis image;
    colorbar;
    xlabel('measurement k');
    ylabel('measurement i');
    title({'cos(\theta_{ik})', bench_names{s}});
end
exportgraphics(gcf, 'figures/b3_overlap.png');
snapnow;

% phantom at p = 16 and p = 64
figure;
subplot(1, 2, 1);
imagesc(make_phantom(16, 'shepp'), [0 1]);
axis image off;
title('Shepp-Logan, p = 16');
subplot(1, 2, 2);
imagesc(make_phantom(64, 'shepp'), [0 1]);
axis image off;
title('Shepp-Logan, p = 64');
colormap gray;
exportgraphics(gcf, 'figures/b3_phantom.png');
snapnow;
