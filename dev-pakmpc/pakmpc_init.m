function c = pakmpc_init(o)
% Koopman MPC controller state for pakmpc_step. o: adapt, rho, gamma, umax, rlqr, jc (see pakmpc_sim).

p = params(); hp = hyperparams();
hp.rho = o.rho; hp.gamma = o.gamma;
N = hp.N;
m = quat_koopman(hp.N_phi, p.Js, p.dt); % controller model, nominal inertia
n = m.n;

% terminal weight: DARE of the linearization at the target, w+ = w + Ts inv(Jc0) u, q_v+ = q_v + Ts/2 w
sysd = c2d(ss([zeros(3, 6); 0.5*eye(3) zeros(3)], [inv(p.Js); zeros(3)], eye(6), 0), p.dt);
p6 = idare(sysd.A, sysd.B, p.Q(1)*eye(6), o.rlqr*eye(3));
t6 = [eye(3) zeros(3, 4); zeros(3, 4) eye(3)]; % [w; q] -> [w; q_v]
pz = m.c'*t6'*p6*t6*m.c;

% QP matrices, Eqs. (32)-(34), cost on z - Phi(x_e)
c.zr = repmat(m.lift([0; 0; 0; 1; 0; 0; 0]), N + 1, 1);
c.qb = blkdiag(kron(eye(N), m.c'*p.Q*m.c), pz);
c.rb = kron(eye(N), p.R);
c.su = [eye(3*N) zeros(3*N, 1)];
c.ab = zeros((N + 1)*n, n); ak = eye(n);
for i = 0:N
    c.ab(i*n + (1:n), :) = ak;
    ak = m.a*ak;
end

c.m = m;
c.mt = quat_koopman(hp.N_phi, o.jc, p.dt); % true inertia, for the exact Delta B only
c.hp = hp; c.N = N; c.n = n;
c.adapt = o.adapt; c.umax = o.umax; c.gamma_e = p.gamma_e;
c.qpopt = optimoptions('quadprog', 'Display', 'off');
c.s = struct('db', zeros(n, 3), 'uw', zeros(3, 0), 'dzw', zeros(n, 0), ...
    'm', zeros(n, 3), 'v', zeros(n, 3), 't', 0); % Delta B and its Adam state
c.z1 = []; c.zp = []; c.bp = []; c.up = [];
end
