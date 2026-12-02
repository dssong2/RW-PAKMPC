function tau = pakmpc_block(wm, qm)
% PAKMPC for the Simulink Controller block. Options come from pakmpc_opt in the base workspace
% (see pakmpc_init). The model's StartFcn runs "clear pakmpc_block" so each simulation starts fresh.
persistent c
if isempty(c), c = pakmpc_init(evalin('base', 'pakmpc_opt')); end
x = [wm(:); qm(:)];
[tau, c] = pakmpc_step(c, x, x);
end
