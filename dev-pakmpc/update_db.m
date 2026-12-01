function s = update_db(s, u, dz, hp)
% One step of the online Delta B update, Eqs. (25)-(27).
% s: db, uw, dzw (data window), m, v, t (Adam). u = u_(k-1), dz = dz_k.
s.uw = [s.uw u];
s.dzw = [s.dzw dz];
if size(s.uw, 2) > hp.Hw
    s.uw = s.uw(:, 2:end);
    s.dzw = s.dzw(:, 2:end);
end
if size(s.uw, 2) < hp.Hw, return; end
lam = diag(hp.lambda.^(hp.Hw:-1:1)); % weights from the sum in (25)
g = -2/hp.Hw*(s.dzw - s.db*s.uw)*lam*s.uw' + hp.gamma*sign(s.db); % Eq. (26)
s.t = s.t + 1;
s.m = hp.beta1*s.m + (1 - hp.beta1)*g;
s.v = hp.beta2*s.v + (1 - hp.beta2)*g.^2;
mh = s.m/(1 - hp.beta1^s.t);
vh = s.v/(1 - hp.beta2^s.t);
s.db = s.db - hp.rho*mh./(sqrt(vh) + hp.epsilon);
end
