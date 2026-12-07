function [CR, sig, CNR] = detectability(A, lambda, delta, nu, bgmask)

p = sqrt(size(A, 2));
X0 = make_phantom(p, 'shepp'); % the patient without the anomaly
x1 = X0(:) + delta;
a = max(delta); % contrast

Rdelta = reg_recon(A, A*delta, lambda); % anomaly alone, exact data
CR = max(Rdelta)/a;

noise_vals = [];
for t = 1:10 % 10 noise draws
    [~, v] = measure(A, x1, nu);
    noise_img = reg_recon(A, v, lambda); % A_lambda^dagger v
    noise_vals = [noise_vals; noise_img(bgmask(:))];
end
sig = std(noise_vals);
CNR = a*CR/sig;

end
