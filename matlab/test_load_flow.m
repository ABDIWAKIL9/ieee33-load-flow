% Run with: runtests("test_load_flow")
feeder = readtable(fullfile(fileparts(which("solve_load_flow")), "..", "feeder33.csv"));
base_kv = 12.66;

%% Published base case
[v, loss_kva] = solve_load_flow(feeder, base_kv);
[v_min, bus_min] = min(abs(v));
assert(abs(real(loss_kva) - 202.68) < 0.01)
assert(abs(imag(loss_kva) - 135.14) < 0.01)
assert(abs(v_min - 0.9131) < 0.0001)
assert(bus_min == 18)

%% Nodal power balance
% The voltages must satisfy S = V conj(Y V), which the sweep never uses
[v, loss_kva] = solve_load_flow(feeder, base_kv);
Y = zeros(33);
for k = 1:height(feeder)
    ends = [feeder.from_bus(k), feeder.to_bus(k)];
    y = base_kv^2 / complex(feeder.r_ohm(k), feeder.x_ohm(k));
    Y(ends, ends) = Y(ends, ends) + y * [1 -1; -1 1];
end
injected = v .* conj(Y * v) * 1000;
s = complex(feeder.p_kw, feeder.q_kvar);
assert(max(abs(injected(feeder.to_bus) + s)) < 1e-3)
assert(abs(injected(1) - sum(s) - loss_kva) < 1e-3)

%% Two-bus exact solution
% Resistive case: V^2 - V + R P = 0, with R P = 0.09 pu, so V = 0.9
two_bus = table(1, 2, 0.09, 0, 1000, 0, 'VariableNames', feeder.Properties.VariableNames);
v = solve_load_flow(two_bus, 1);
assert(abs(abs(v(2)) - 0.9) < 1e-8)

%% Overload raises an error
heavy = feeder;
heavy.p_kw = 10 * heavy.p_kw;
heavy.q_kvar = 10 * heavy.q_kvar;
assert(error_id(heavy, base_kv) == "load_flow:noConvergence")

%% Non-radial feeder raises an error
loop = feeder;
loop.to_bus(end) = 1;
assert(error_id(loop, base_kv) == "load_flow:topology")

function id = error_id(feeder, base_kv)
id = "";
try
    solve_load_flow(feeder, base_kv);
catch err
    id = string(err.identifier);
end
end
