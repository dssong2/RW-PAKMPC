function r = pakmpc_sim(o)
% One closed-loop run of the Koopman MPC on the ode45 plant, Sec. V-C case (no target torque).
% o fields (all optional, defaults below):
%   adapt   0 no Delta B, 1 online Delta B (update_db), 2 exact Delta B from the true inertia
%   rho, gamma   learning rate and l1 weight of the Delta B update
%   tend    final time, s
%   wheels  0 direct torque (bound 20 N m), 1 four 1 N m, 75 N m s wheels (MPC bound 0.95 N m)
%   rlqr    R of the terminal LQR that gives P (the paper's LMI (43) has no solution here)
%   jc, q0  true inertia and initial attitude of the plant
%   seed    measurement noise seed
%   dscale  scale on the disturbance tau_d

p = params();
d = struct('adapt', 0, 'rho', 0, 'gamma', 0, 'tend', 250, 'wheels', 0, 'rlqr', 1, ...
    'jc', p.Jc, 'q0', p.q0, 'seed', 1, 'dscale', 1);
f = fieldnames(o);
for k = 1:numel(f), d.(f{k}) = o.(f{k}); end
o = d;
p.Jc = o.jc;
o.umax = p.umax;
if o.wheels, o.umax = 0.95; end % no wheel is asked for more than 1 N m after allocation
c = pakmpc_init(o);
dt = p.dt;
t = 0:dt:o.tend; nt = numel(t);
sd = 1e-4; % noise std on q_v and w
dist = @(t) o.dscale*[0.1*sin(0.075*t); -0.2*sin(0.1*t); 0.15*sin(0.1*t)];
opts = odeset('RelTol', 1e-8, 'AbsTol', 1e-10);
rs = RandStream('mt19937ar', 'Seed', o.seed);
x = zeros(7, nt); x(:, 1) = [p.w0; o.q0/norm(o.q0)];
tau = zeros(3, nt - 1);
if o.wheels
    rw = rw_params('high_torque');
    rw.taumax = 1; rw.hmax = 75;
    jl = p.Jc - rw.jw*(rw.wt*rw.wt'); % Jc is the total inertia with rotors locked
    pw = zeros(4, nt); % wheel speeds relative to the body, rad/s
    drift = zeros(4, 1);
    rsw = RandStream('mt19937ar', 'Seed', 2);
end
st = zeros(1, nt - 1); en = 0;
for k = 1:nt - 1
    xm = x(:, k);
    xm([1:3 5:7]) = xm([1:3 5:7]) + sd*randn(rs, 6, 1);
    xm(4:7) = xm(4:7)/norm(xm(4:7));
    t0 = tic;
    [tau(:, k), c] = pakmpc_step(c, xm, x(:, k));
    st(k) = toc(t0);

    tk = t(k); tauk = tau(:, k);
    if o.wheels
        % applied wheel torque, same law as rw_limits.m: command minus torque error, then limits
        mm = -rw.wp*tauk - (rw.sigma*randn(rsw, 4, 1) + rw.b(:) + drift);
        drift = drift + rw.sigd*sqrt(dt)*randn(rsw, 4, 1);
        for i = 1:4
            mm(i) = min(max(mm(i), -rw.taumax), rw.taumax);
            room = max(rw.hmax - rw.jw*abs(pw(i, k)), 0)/dt;
            if sign(mm(i)) == sign(pw(i, k)) && abs(mm(i)) > room
                mm(i) = sign(mm(i))*room;
            end
        end
        [~, xx] = ode45(@(r, y) rw_ode(y, mm, dist(tk + r), p.Jc, jl, rw), [0 dt], [x(:, k); pw(:, k)], opts);
        pw(:, k + 1) = xx(end, 8:11)';
        en = en + sum(abs(mm.*(pw(:, k) + pw(:, k + 1))/2))*dt; % motor torque times wheel speed
    else
        [~, xx] = ode45(@(r, y) attitude_ode(y, tauk + dist(tk + r), p.Jc), [0 dt], x(:, k), opts);
    end
    x(:, k + 1) = xx(end, 1:7)';
    x(4:7, k + 1) = x(4:7, k + 1)/norm(x(4:7, k + 1));
end

qv = vecnorm(x(5:7, :));
win = t >= t(end) - 10;
r.ssqv = mean(qv(win)); % steady state: mean over the last 10 s
r.ssw = mean(vecnorm(x(1:3, win)));
r.settle = t(min(find(qv > 0.05*qv(1), 1, 'last') + 1, nt)); % 5% of the initial |q_v|
r.settle1 = t(min(find(qv > 1e-2, 1, 'last') + 1, nt)); % |q_v| stays below 1e-2
r.effort = sum(vecnorm(tau).^2)*dt;
r.iqv = sum(qv)*dt;
r.steptime = mean(st);
r.t = t; r.x = x; r.tau = tau;
if o.wheels
    r.pw = pw; r.h = rw.jw*pw;
    r.margin = 1 - max(abs(r.h(:)))/rw.hmax; % momentum margin
    r.energy = en; % actuator energy, J
end
end

function dy = rw_ode(y, mm, td, jc, jl, rw)
% body + 4 wheels, as in rw_eom.m: y = [w; q; p]
w = y(1:3); q = y(4:7); pw = y(8:11);
fr = rw.cth*pw;
dw = jl \ (-cross(w, jc*w + rw.jw*rw.wt*pw) - rw.wt*(mm - fr) + td);
dp = (mm - fr)/rw.jw - rw.wt'*dw;
dy = [dw; omega_mat(w)*q; dp];
end
