% Sweep of target inertia and disturbance scale (50, 100, 150%), ideal torque and 1 N m wheels,
% non-adaptive vs adaptive, paper's initial state.
% Target inertia scale s: Jc(s) = Js + s (Jc - Js). Saves sweep_jd.mat and sweep_jd.png.

p = params();
sj = [0.5 1 1.5]; sd = [0.5 1 1.5];
[a, c, i, j] = ndgrid(1:2, 1:2, 1:3, 1:3); % actuation, controller, inertia, disturbance
n = numel(a);
out = zeros(n, 4);
parfor k = 1:n
    rho = [1e-5 1e-6]; % learning rate: ideal torque, wheels
    o = struct('jc', p.Js + sj(i(k))*(p.Jc - p.Js), 'dscale', sd(j(k)), 'wheels', a(k) - 1, ...
        'adapt', c(k) - 1, 'rho', (c(k) - 1)*rho(a(k)));
    r = pakmpc_sim(o);
    out(k, :) = [r.ssqv r.ssw r.settle1 r.effort];
end
save('sweep_jd.mat', 'sj', 'sd', 'a', 'c', 'i', 'j', 'out');

acts = {'ideal torque', 'wheels'};
figure('Position', [100 100 900 600]);
tl = tiledlayout(2, 3, 'TileSpacing', 'compact');
for aa = 1:2
    na = reshape(out(a == aa & c == 1, 1), 3, 3); % rows inertia, cols disturbance
    ad = reshape(out(a == aa & c == 2, 1), 3, 3);
    fprintf('\n%s, steady-state ||q_v|| (rows: inertia 50/100/150%%, cols: disturbance 50/100/150%%)\n', acts{aa});
    fprintf('non-adaptive:\n'); disp(na);
    fprintf('adaptive:\n'); disp(ad);
    fprintf('change (%%):\n'); disp(round(100*(ad - na)./na));
    nexttile; imagesc(sd*100, sj*100, na); axis xy; colorbar; title([acts{aa} ', non-adaptive']);
    ylabel('target inertia (%)'); xlabel('disturbance (%)');
    nexttile; imagesc(sd*100, sj*100, ad); axis xy; colorbar; title([acts{aa} ', adaptive']);
    xlabel('disturbance (%)');
    nexttile; imagesc(sd*100, sj*100, 100*(ad - na)./na); axis xy; colorbar; title('change (%)');
    xlabel('disturbance (%)');
end
title(tl, 'Steady-state ||q_v||');
exportgraphics(gcf, 'sweep_jd.png', 'Resolution', 150);
