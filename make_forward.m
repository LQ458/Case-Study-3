function A = make_forward(P, Q, D, w)

U = D - Q;


%finding r, r = (u'p - u's)/(u'u), r is the scalar factor

path_length_squared = sum(U.^2, 2); %denominator, Ux^2 + Uy^2

%numerator
direction_dot_pixel = U * P'; % u'p
direction_dot_source = sum(U.*Q, 2); %

%indivudal entries division ./
r = (direction_dot_pixel-direction_dot_source)./ path_length_squared; 

r = min(1, max(0, r)); %max(0, r)replace neg value with 0, min replace values >1 with 1.


closest_x = Q(:,1) + r.* U(:,1); % c = s + ru
closest_y = Q(:,2) + r.* U(:, 2); 

dx = P(:, 1)' - closest_x;
dy = P(:, 2)' - closest_y;

distanced_squared = dx.^2 + dy.^2; %sq every entry

A = exp(-distanced_squared/(2*w^2)); 

end