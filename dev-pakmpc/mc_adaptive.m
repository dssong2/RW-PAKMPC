% Paired Monte Carlo of controllers from random initial attitudes, run as a batch job.
% Every controller gets the same attitudes and noise seeds.
% Optional workspace inputs: nr (runs per controller, default 20), opt (extra pakmpc_sim fields,
% e.g. wheels), names/ad/rho/gam (controller list), tag (file name suffix).
% Saves mc_adaptive_<tag>.mat and prints medians and the change vs the first controller.

if ~exist('nr', 'var'), nr = 20; end
if ~exist('opt', 'var'), opt = struct(); end
if ~exist('tag', 'var'), tag = 'ideal'; end
if ~exist('names', 'var')
    names = {'non-adaptive', 'exact dB', 'adaptive g0 1e-5', 'adaptive paper'};
    ad = [0 2 1 1]; rho = [0 0 1e-5 1e-7]; gam = [0 0 0 1e-3];
end
rs = RandStream('mt19937ar', 'Seed', 42);
q0s = randn(rs, 4, nr); q0s = q0s./vecnorm(q0s); q0s = q0s.*sign(q0s(1, :)); % q0 >= 0
nc = numel(names);
base = opt;
if ~isfield(base, 'tend'), base.tend = 300; end

out = zeros(nr*nc, 6);
parfor j = 1:nr*nc
    [i, c] = ind2sub([nr nc], j);
    o = base; o.q0 = q0s(:, i); o.seed = i; o.adapt = ad(c); o.rho = rho(c); o.gamma = gam(c);
    r = pakmpc_sim(o);
    out(j, :) = [r.effort r.ssqv r.ssw r.iqv r.settle r.settle1];
end
out = reshape(out, nr, nc, 6); % runs x controllers x metrics
save(['mc_adaptive_' tag '.mat'], 'opt', 'names', 'q0s', 'out');

mets = {'effort', 'ss |q_v|', 'ss |w|', 'int |q_v|', 'settle 5%', 'settle 1e-2'};
fprintf('%s, %d runs\n%-18s', tag, nr, 'median'); fprintf(' %13s', mets{:}); fprintf('\n');
for c = 1:nc
    fprintf('%-18s', names{c}); fprintf(' %13.4g', median(out(:, c, :))); fprintf('\n');
end
fprintf('\nchange vs %s: median %% change, runs improved / %d, sign-rank p\n', names{1}, nr);
for c = 2:nc
    fprintf('%-18s', names{c});
    for m = 1:numel(mets)
        d = (out(:, c, m) - out(:, 1, m))./out(:, 1, m);
        fprintf(' %+6.1f%% %2d p%.3f', 100*median(d), sum(d < 0), signrank(out(:, c, m), out(:, 1, m)));
    end
    fprintf('\n');
end
