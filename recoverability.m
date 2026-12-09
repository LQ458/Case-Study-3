function rmap = recoverability(AK, lambda)

G = full(AK'*AK);
Z = (G + lambda*eye(size(G, 1))) \ G; % solve (G + lambda I) Z = G, no inverse
rmap = diag(Z); % diag of R_K, one value per pixel

end
