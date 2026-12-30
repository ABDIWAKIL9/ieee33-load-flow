function [v, loss_kva, iteration] = solve_load_flow(feeder, base_kv)
%SOLVE_LOAD_FLOW Backward/forward sweep for a balanced radial feeder.
%   feeder    table with from_bus, to_bus, r_ohm, x_ohm, p_kw and q_kvar.
%             The constant-power load of each row is at its to_bus.
%   base_kv   line voltage of the source, bus 1 (kV)
%   v         complex bus voltages (pu), bus 1 first
%   loss_kva  total loss: real part in kW, imaginary part in kvar
%   iteration number of sweeps used

tol = 1e-10;      % largest voltage change allowed at convergence (pu)
max_iter = 100;

f = feeder.from_bus;
t = feeder.to_bus;
n_branch = height(feeder);
n_bus = n_branch + 1;

if ~isequal(sort(t), (2:n_bus)')
    error("load_flow:topology", "Buses must be numbered 1..n, each supplied by one branch.");
end
seen = false(n_bus, 1);
seen(1) = true;
for k = 1:n_branch
    if ~ismember(f(k), 1:n_bus) || ~seen(f(k))
        error("load_flow:topology", "Branch %d-%d: list branches from bus 1 outward.", f(k), t(k));
    end
    seen(t(k)) = true;
end

% Per unit on a 1000 kVA base
z = complex(feeder.r_ohm, feeder.x_ohm) / base_kv^2;
s = complex(feeder.p_kw, feeder.q_kvar) / 1000;
v = complex(ones(n_bus, 1));

for iteration = 1:max_iter
    v_old = v;

    % Backward sweep: add load currents from the feeder ends to the source
    i_bus = complex(zeros(n_bus, 1));
    i_bus(t) = conj(s ./ v(t));
    for k = n_branch:-1:1
        i_bus(f(k)) = i_bus(f(k)) + i_bus(t(k));
    end
    i_branch = i_bus(t);

    % Forward sweep: subtract voltage drops from the source to the ends
    for k = 1:n_branch
        v(t(k)) = v(f(k)) - z(k) * i_branch(k);
    end

    if max(abs(v - v_old)) < tol
        loss_kva = sum(z .* abs(i_branch).^2) * 1000;
        return
    end
end
error("load_flow:noConvergence", ...
    "No convergence in %d iterations (load may be too high).", max_iter);
end
