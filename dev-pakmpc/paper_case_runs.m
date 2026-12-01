% Paper's Sec. V-C initial state: ideal torque and 1 N m wheels,
% non-adaptive vs adaptive. Saves paper_case_runs.mat, slide19_ideal.png, slide20_wheels.png.

os = {struct(), struct('adapt', 1, 'rho', 1e-5), ...
    struct('wheels', 1), struct('wheels', 1, 'adapt', 1, 'rho', 1e-6)};
names = {'ideal, non-adaptive', 'ideal, adaptive', 'wheels, non-adaptive', 'wheels, adaptive'};
res = cell(1, 4);
parfor c = 1:4
    res{c} = pakmpc_sim(os{c});
end
save('paper_case_runs.mat', 'names', 'os', 'res');

fprintf('%-22s %10s %10s %10s %10s %10s %10s %10s %8s\n', 'case', 'ss |q_v|', 'ss |w|', 'settle 5%', ...
    'to 1e-2', 'effort', 'step (ms)', 'energy J', 'margin');
for c = 1:4
    r = res{c};
    if c > 2, e = r.energy; mg = r.margin; else, e = NaN; mg = NaN; end
    fprintf('%-22s %10.3e %10.3e %10.1f %10.1f %10.3e %10.2f %10.1f %8.2f\n', names{c}, r.ssqv, r.ssw, ...
        r.settle, r.settle1, r.effort, 1e3*r.steptime, e, mg);
end
fprintf('Sun et al. Table III: PAKMPC ss |q_v| 2.1e-3, ss |w| 2.2e-4, effort 4.8e4, step 0.010 s;\n');
fprintf('non-adaptive 2.8e-3, 2.1e-4, 1.8e5, 0.009 s\n');

% slide 19: ideal torque
figure('Position', [100 100 700 450]);
tl = tiledlayout(2, 1, 'TileSpacing', 'compact');
nexttile; hold on; for c = 1:2, plot(res{c}.t, vecnorm(res{c}.x(5:7, :))); end
set(gca, 'YScale', 'log'); grid on; ylabel('||q_v||'); legend('non-adaptive', 'adaptive');
nexttile; hold on; for c = 1:2, plot(res{c}.t, vecnorm(res{c}.x(1:3, :))); end
set(gca, 'YScale', 'log'); grid on; ylabel('||\omega|| (rad/s)');
xlabel(tl, 'Time (s)'); title(tl, 'Ideal torque');
exportgraphics(gcf, 'slide19_ideal.png', 'Resolution', 150);

% slide 20: wheels
r = res{4};
figure('Position', [100 100 800 600]);
tl = tiledlayout(2, 2, 'TileSpacing', 'compact');
nexttile; hold on; for c = 3:4, plot(res{c}.t, vecnorm(res{c}.x(5:7, :))); end
set(gca, 'YScale', 'log'); grid on; ylabel('||q_v||'); legend('non-adaptive', 'adaptive');
nexttile; hold on; for c = 3:4, plot(res{c}.t, vecnorm(res{c}.x(1:3, :))); end
set(gca, 'YScale', 'log'); grid on; ylabel('||\omega|| (rad/s)');
nexttile; plot(r.t, r.pw'); grid on; ylabel('wheel speed p_i (rad/s)'); legend('1', '2', '3', '4');
nexttile; plot(r.t, r.h'); hold on; yline([-75 75], 'k--'); grid on; ylabel('h_{w,i} (N m s)');
xlabel(tl, 'Time (s)'); title(tl, 'Reaction wheels, adaptive (bottom row)');
exportgraphics(gcf, 'slide20_wheels.png', 'Resolution', 150);
