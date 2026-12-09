function [CR, sig, CNR] = detectability(A, lambda, delta, nu, bgmask)

p = sqrt(size(A, 2));
X0 = make_phantom(p, 'shepp'); % the patient without the anomaly
x1 = X0(:) + delta;
a = max(delta); % contrast

V = zeros(size(A, 1), 10);
for t = 1:10 % 10 noise draws
    [~, V(:, t)] = measure(A, x1, nu);
end

Z = reg_recon(A, [A*delta, V], lambda); % one solve: column 1 is R*delta, the rest are A_lambda^dagger v
CR = max(Z(:, 1))/a;
noise_vals = Z(bgmask(:), 2:end); % background pixels, all 10 draws
sig = std(noise_vals(:));
CNR = a*CR/sig;

end
