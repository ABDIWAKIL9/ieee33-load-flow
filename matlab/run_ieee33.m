% IEEE 33-bus base case: print the results and plot the voltage profile
here = fileparts(mfilename("fullpath"));
feeder = readtable(fullfile(here, "..", "feeder33.csv"));
[v, loss_kva, iterations] = solve_load_flow(feeder, 12.66);
vm = abs(v);
[v_min, bus_min] = min(vm);

fprintf("Converged in %d iterations\n", iterations);
fprintf("Active loss:     %.2f kW\n", real(loss_kva));
fprintf("Reactive loss:   %.2f kvar\n", imag(loss_kva));
fprintf("Minimum voltage: %.4f pu at bus %d\n", v_min, bus_min);
fprintf("Buses < 0.95 pu: %d\n", sum(vm < 0.95));

% Each lateral starts at the main-feeder bus that supplies it (2, 3 and 6)
paths = {1:18, [2 19:22], [3 23:25], [6 26:33]};
names = ["Main feeder", "Lateral from bus 2", "Lateral from bus 3", "Lateral from bus 6"];
styles = ["-o", "-s", "-d", "-^"];

figure("Color", "w");
hold on
for k = 1:numel(paths)
    buses = paths{k};
    % Main-feeder bus b is b - 1 line sections from the source
    x = buses(1) - 1 + (0:numel(buses) - 1);
    plot(x, vm(buses), styles(k), "LineWidth", 1.3, "MarkerSize", 5, "DisplayName", names(k));
    text(x(end), vm(buses(end)) - 0.004, "Bus " + buses(end), ...
        "HorizontalAlignment", "center", "FontSize", 8);
end
yline(0.95, "--", "DisplayName", "0.95 pu reference");
hold off
grid on
box on
xlim([-0.5 18])
ylim([0.905 1.004])
xlabel("Line sections from the source (bus 1)")
ylabel("Voltage magnitude (pu)")
legend("Location", "northeast")
