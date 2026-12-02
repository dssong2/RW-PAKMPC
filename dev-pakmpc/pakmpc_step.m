function [tau, c] = pakmpc_step(c, xm, xt)
% One controller step. xm = measured [w; q], xt = true [w; q] (used only when c.adapt = 2).

m = c.m; N = c.N; n = c.n;
w = xm(1:3);
phi = m.lift(xm);
bn = m.b(xm); % nominal B(x_k), Eq. (20)
if c.adapt == 1 && ~isempty(c.zp)
    c.s = update_db(c.s, c.up, phi - m.a*c.zp - c.bp*c.up, c.hp);
elseif c.adapt == 2
    c.s.db = c.mt.b(xt) - bn;
end
b = bn + c.s.db;

bb = zeros((N + 1)*n, 3*N);
for i = 1:N
    for j = 1:i
        bb(i*n + (1:n), 3*(j - 1) + (1:3)) = c.ab((i - j)*n + (1:n), :)*b;
    end
end
if isempty(c.z1), e = zeros(n, 1); else, e = phi - c.z1; end % interpolated initial state, Eq. (31)
sv = [bb c.ab*e];
hreg = zeros(3*N + 1); hreg(end) = c.gamma_e*(e'*e);
H = 2*(sv'*c.qb*sv + c.su'*c.rb*c.su + hreg); H = (H + H')/2;
f = 2*sv'*c.qb*(c.ab*phi - c.zr);
g = m.u2tau(w, zeros(3, 1)); % |tau_i| <= umax mapped to u, w held over the horizon
lb = [repmat(-c.umax - g, N, 1); 0];
ub = [repmat(c.umax - g, N, 1); double(any(e))];
v = quadprog(H, f, [], [], [], [], lb, ub, [], c.qpopt);
if isempty(v), v = zeros(3*N + 1, 1); end

u = v(1:3);
c.z1 = m.a*(phi + v(end)*e) + b*u;
tau = min(max(m.u2tau(w, u), -c.umax), c.umax);
c.zp = phi; c.bp = bn; c.up = m.tau2u(w, tau);
end
