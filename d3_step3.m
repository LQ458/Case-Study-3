% D.3 Step 3: our strategy against the three simple ones on the same 20 practice scanners
clear;
clc;
close all;
if ~isfolder('figures')
    mkdir('figures'); % saved figures for the report
end
rng(4); % same random selections every run

m = 150; % measurement budget
lambda = 0.1; % penalty used by score_design
seeds = 1:20;
names = {'random', 'strongest', 'evenly spaced', 'ours'};
J = zeros(numel(seeds), 4);
T = zeros(numel(seeds), 1); % time of choose_measurements
W = zeros(numel(seeds), 1); % beam width of each scanner
B = zeros(numel(seeds), 1); % blocked side of each scanner
fprintf('seed, q, w (px), blocked side (0 = none), J random, J strongest, J evenly spaced, J ours\n');
for k = 1:numel(seeds)
    D = make_scanner(seeds(k));
    M = size(D.A, 1);
    [~, order] = sort(D.A*ones(size(D.A, 2), 1), 'descend');
    tic;
    S_ours = choose_measurements(D.A, m);
    T(k) = toc;
    J(k, 1) = score_design(D, randperm(M, m));
    J(k, 2) = score_design(D, order(1:m));
    J(k, 3) = score_design(D, round(linspace(1, M, m)));
    J(k, 4) = score_design(D, S_ours);
    W(k) = D.w;
    B(k) = D.blocked;
    fprintf('%d %d %.2f %d %.1f %.1f %.1f %.1f\n', seeds(k), D.q, D.w, D.blocked, J(k, :));
end

fprintf('\nstrategy, mean J, worst J, best J\n');
for t = 1:4
    fprintf('%s %.1f %.1f %.1f\n', names{t}, mean(J(:, t)), min(J(:, t)), max(J(:, t)));
end
fprintf('ours beats the random baseline (J > 0) on %d of %d scanners\n', nnz(J(:, 4) > 0), numel(seeds));
fprintf('slowest choose_measurements: %.3f s\n', max(T));
fprintf('ours, mean J by beam width: w < 0.8 %.1f (%d), 0.8 to 1.0 %.1f (%d), w > 1.0 %.1f (%d)\n', ...
    mean(J(W < 0.8, 4)), nnz(W < 0.8), mean(J(W >= 0.8 & W <= 1, 4)), nnz(W >= 0.8 & W <= 1), mean(J(W > 1, 4)), nnz(W > 1));
fprintf('ours, mean J: blocked side %.1f (%d), no blocked side %.1f (%d)\n', mean(J(B > 0, 4)), nnz(B > 0), mean(J(B == 0, 4)), nnz(B == 0));

% score distributions
figure('Position', [100 100 700 400]);
for t = 1:4
    plot(t*ones(numel(seeds), 1), J(:, t), 'ko');
    hold on;
    plot(t + [-0.2 0.2], mean(J(:, t))*[1 1], 'r-', 'LineWidth', 2); % mean
end
yline(0, ':');
xlim([0.5 4.5]);
xticks(1:4);
xticklabels(names);
ylabel('score J');
title(sprintf('Step 3: %d practice scanners, m = %d (red: mean)', numel(seeds), m));
exportgraphics(gcf, 'figures/d3_step3_scores.png');
snapnow; % put this figure in the published output now

% what the chosen rows have in common, and what that does to R_K, on scanner seed 1
D = make_scanner(1);
M = size(D.A, 1);
p = D.p;
[~, order] = sort(D.A*ones(size(D.A, 2), 1), 'descend');
shown = {randperm(M, m), order(1:m), choose_measurements(D.A, m)};
shown_names = names([1 2 4]);
cover = zeros(p*p, 3);
rdiag = zeros(p*p, 3);
fprintf('\nseed 1 (blocked side %d): strategy, mean cos between chosen rows, mean diag(R_K), min diag(R_K)\n', D.blocked);
for t = 1:3
    AK = D.A(shown{t}, :);
    An = AK ./ vecnorm(AK, 2, 2);
    C = An*An'; % cosines between chosen rows
    RK = reg_recon(AK, AK, lambda); % R_K = (A_K'A_K + lambda I)^-1 A_K'A_K
    cover(:, t) = sum(AK, 1)';
    rdiag(:, t) = diag(RK);
    fprintf('%s %.3f %.3f %.3f\n', shown_names{t}, (sum(C(:)) - m)/(m*(m - 1)), mean(rdiag(:, t)), min(rdiag(:, t)));
end

figure('Position', [100 100 1000 600]);
for t = 1:3
    subplot(2, 3, t);
    imagesc(reshape(cover(:, t), p, p), [0 max(cover(:))]); % same scale for all three
    axis image off;
    colorbar;
    title({shown_names{t}, 'coverage of chosen rows'});
    subplot(2, 3, 3 + t);
    imagesc(reshape(rdiag(:, t), p, p), [0 1]);
    axis image off;
    colorbar;
    title({shown_names{t}, 'diagonal of R_K'});
end
colormap gray;
exportgraphics(gcf, 'figures/d3_step3_rk.png');
snapnow;

% versions we tried and rejected, on the same 20 scanners
tried = {'coverage greedy', 'average overlap', 'worst overlap'};
Jt = zeros(numel(seeds), 3);
for k = 1:numel(seeds)
    D = make_scanner(seeds(k));
    Jt(k, 1) = score_design(D, pick_coverage(D.A, m));
    Jt(k, 2) = score_design(D, pick_overlap(D.A, m, 'average'));
    Jt(k, 3) = score_design(D, pick_overlap(D.A, m, 'worst'));
end
fprintf('\nrejected version, mean J, worst J, scanners with J > 0\n');
for t = 1:3
    fprintf('%s %.1f %.1f %d\n', tried{t}, mean(Jt(:, t)), min(Jt(:, t)), nnz(Jt(:, t) > 0));
end

function S = pick_coverage(A, m)
% add the row that reaches the least covered pixels most
c = zeros(1, size(A, 2)); % coverage so far
S = zeros(1, m);
for k = 1:m
    gain = A*(1./(c + 1))';
    gain(S(1:k-1)) = -Inf;
    [~, i] = max(gain);
    S(k) = i;
    c = c + A(i, :);
end
end

function S = pick_overlap(A, m, how)
% add the row least similar (cos) to the chosen rows, by worst or average overlap
An = A ./ vecnorm(A, 2, 2);
C = An*An'; % cos between rows
[~, i] = max(sum(A, 2)); % start from the strongest row
S = zeros(1, m);
S(1) = i;
score = C(:, i);
for k = 2:m
    score(S(1:k-1)) = Inf;
    [~, i] = min(score);
    S(k) = i;
    if strcmp(how, 'worst')
        score = max(score, C(:, i));
    else
        score = score + C(:, i);
    end
end
end
