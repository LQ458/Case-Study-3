% D.3 Step 1: three simple selection strategies on 20 practice scanners
clear;
clc;
close all;
if ~isfolder('figures')
    mkdir('figures'); % saved figures for the report
end
rng(4); % same random selections every run

m = 150; % measurement budget
seeds = 1:20;
names = {'random', 'strongest', 'evenly spaced'};
J = zeros(numel(seeds), 3);
fprintf('seed, q, w (px), blocked side, J random, J strongest, J evenly spaced\n');
for k = 1:numel(seeds)
    D = make_scanner(seeds(k));
    M = size(D.A, 1); % number of candidate rows
    S_random = randperm(M, m);
    [~, order] = sort(D.A*ones(size(D.A, 2), 1), 'descend'); % row sums A*1, largest first
    S_strong = order(1:m);
    S_even = round(linspace(1, M, m));
    J(k, 1) = score_design(D, S_random);
    J(k, 2) = score_design(D, S_strong);
    J(k, 3) = score_design(D, S_even);
    fprintf('%d %d %.2f %d %.1f %.1f %.1f\n', seeds(k), D.q, D.w, D.blocked, J(k, :));
end

fprintf('\nstrategy, mean J, worst J, best J\n');
for t = 1:3
    fprintf('%s %.1f %.1f %.1f\n', names{t}, mean(J(:, t)), min(J(:, t)), max(J(:, t)));
end

% score distributions
figure('Position', [100 100 600 400]);
for t = 1:3
    plot(t*ones(numel(seeds), 1), J(:, t), 'ko');
    hold on;
    plot(t + [-0.2 0.2], mean(J(:, t))*[1 1], 'r-', 'LineWidth', 2); % mean
end
yline(0, ':');
xlim([0.5 3.5]);
xticks(1:3);
xticklabels(names);
ylabel('score J');
title(sprintf('Step 1: %d practice scanners, m = %d (red: mean)', numel(seeds), m));
exportgraphics(gcf, 'figures/d3_step1_scores.png');
snapnow; % put this figure in the published output now

% what the worst strategy picks, on scanner seed 1
[~, worst] = min(mean(J));
D = make_scanner(1);
M = size(D.A, 1);
p = D.p;
[~, order] = sort(D.A*ones(size(D.A, 2), 1), 'descend');
selections = {randperm(M, m), order(1:m), round(linspace(1, M, m))};
S_worst = selections{worst};
figure('Position', [100 100 1000 600]);
for t = 1:3
    subplot(2, 3, t);
    imagesc(reshape(sum(D.A(selections{t}, :), 1), p, p)); % coverage of the chosen rows
    axis image off;
    colorbar;
    title({names{t}, 'coverage of chosen rows'});
end
shown = S_worst([1, round(m/2), m]); % first, middle, last chosen row
for t = 1:3
    subplot(2, 3, 3 + t);
    imagesc(reshape(D.A(shown(t), :), p, p), [0 1]); % one sensitivity map
    axis image off;
    title(sprintf('%s: row %d', names{worst}, shown(t)));
end
colormap gray;
exportgraphics(gcf, 'figures/d3_step1_worst.png');
snapnow;
