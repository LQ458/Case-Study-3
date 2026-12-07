function [peak, spread] = psf_stats(Rcols, P, J)

p = sqrt(size(P, 1));
peak = zeros(1, numel(J));
spread = zeros(1, numel(J));

for t = 1:numel(J)
    j = J(t);
    R = Rcols(:, t); % PSF of pixel j
    Delta = sum((P - P(j, :)).^2, 2); % ||p_k - p_j||^2 for every pixel k
    peak(t) = R(j);
    spread(t) = p*sqrt(sum(Delta.*R.^2)/sum(R.^2)); % rms spread in pixels
end

end
