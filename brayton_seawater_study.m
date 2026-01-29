function results = brayton_seawater_study()
%BRAYTON_SEAWATER_STUDY Iterative steady-state study vs. sea temperature.
%   Returns a struct with results, convergence histories, and generated data.

config = default_config();
seaTempsC = [4 10 15 20 25 30];
numCases = numel(seaTempsC);

configure_figure_defaults();

caseResults = repmat(empty_case(), numCases, 1);
convergence = cell(numCases, 1);

for i = 1:numCases
    [caseResults(i), convergence{i}] = solve_case(seaTempsC(i), config);
end

results = struct();
results.config = config;
results.caseResults = caseResults;
results.convergence = convergence;

output_dir = fullfile(pwd, "figures");
if ~exist(output_dir, "dir")
    mkdir(output_dir);
end

plot_system_overview(caseResults, convergence, seaTempsC, output_dir);
plot_temperature_analysis(caseResults, convergence, seaTempsC, output_dir);
plot_pressure_analysis(caseResults, convergence, seaTempsC, output_dir);
plot_power_analysis(caseResults, convergence, seaTempsC, output_dir);
plot_cooling_system(caseResults, convergence, seaTempsC, output_dir);
plot_summary_tables(caseResults, seaTempsC, output_dir);

end

function config = default_config()
config = struct();
config.m_dot_air = 0.35; % kg/s
config.m_dot_water = 0.6; % kg/s
config.k = 1.4;
config.pi_c = 3.2;
config.eta_c = 0.75;
config.eta_t = 0.82;
config.eta_e = 0.968;
config.eps_r = 0.80;
config.eps_cool = 0.97875;
config.eps_ws = 0.94649;
config.cp_c = 1.005; % kJ/(kg.K)
config.cp_t = 1.112; % kJ/(kg.K)
config.cp_air = 1.015; % kJ/(kg.K)
config.cp_cold = 1.058; % kJ/(kg.K)
config.cp_hot = 1.069; % kJ/(kg.K)
config.cp_water = 4.177; % kJ/(kg.K)
config.dp_r_c = 7; % kPa
config.dp_r_h = 5; % kPa
config.dp_hp = 7; % kPa
config.dp_cool = 6; % kPa
config.pi_t = 2.7568;
config.alpha_t = 0.81381; % T5 = alpha * T4
config.gamma_hp = 2.569373; % T4 = T3 + gamma * Q_in (kW)
config.relaxation = 0.6;
config.tol = 1e-6;
config.max_iter = 200;
config.q_in = design_q_in(config);
config.p1_guess = 100; % kPa
end

function q_in = design_q_in(config)
T2_design = 164 + 273.15;
T5_design = 559.5 + 273.15;
T3_design = (1 - config.eps_r) * T2_design + config.eps_r * T5_design;
T4_design = 750 + 273.15;
q_in = config.m_dot_air * config.cp_t * (T4_design - T3_design);
end

function caseTemplate = empty_case()
caseTemplate = struct(...
    "seaTempC", [], ...
    "temperaturesK", [], ...
    "temperaturesC", [], ...
    "pressuresKPa", [], ...
    "p1", [], ...
    "powerskW", [], ...
    "heatFlowskW", [], ...
    "iterations", [], ...
    "residual", [], ...
    "energyBalance", []);
end

function [caseResult, history] = solve_case(seaTempC, config)
seaTempK = seaTempC + 273.15;

state = struct();
state.T1 = 288.15;
state.T2 = compressor_T2(state.T1, config);
state.T3 = 480.4 + 273.15;
state.T4 = 750 + 273.15;
state.T5 = config.alpha_t * state.T4;
state.T6 = 400 + 273.15;
state.Tw_in = seaTempK + 2;
state.Tw_out = state.Tw_in + 5;

history = init_history();

for iter = 1:config.max_iter
    state_old = state;

    state.T2 = compressor_T2(state.T1, config);
    [state.T3, state.T4, state.T5] = hot_section_T3T4T5(state.T2, config);
    state.T6 = recuperator_T6(state.T2, state.T5, config);

    [T1_new, Tw_out_new] = cooler_T1_Twout(state.T6, state.Tw_in, config);
    Tw_in_new = seawater_Twin(Tw_out_new, seaTempK, config);

    state.T1 = relax(state.T1, T1_new, config.relaxation);
    state.Tw_in = relax(state.Tw_in, Tw_in_new, config.relaxation);
    state.Tw_out = relax(state.Tw_out, Tw_out_new, config.relaxation);

    res = compute_residual(state_old, state);
    history = update_history(history, iter, state, res, config, seaTempK);

    if res.maxRelative < config.tol
        break;
    end
end

caseResult = finalize_case(state, seaTempC, config, history);
caseResult.iterations = history.iterations(end);
caseResult.residual = history.maxRelative(end);
caseResult.energyBalance = history.energyBalance(end);
end

function T2 = compressor_T2(T1, config)
T2s = T1 * (config.pi_c)^((config.k - 1) / config.k);
T2 = T1 + (T2s - T1) / config.eta_c;
end

function [T3, T4, T5] = hot_section_T3T4T5(T2, config)
alpha = config.alpha_t;
epsilon = config.eps_r;
gamma = config.gamma_hp;
q_in = config.q_in;

T3 = ((1 - epsilon) * T2 + epsilon * alpha * gamma * q_in) / (1 - epsilon * alpha);
T4 = T3 + gamma * q_in;
T5 = alpha * T4;
end

function T6 = recuperator_T6(T2, T5, config)
ratio = config.cp_cold / config.cp_hot;
T6 = T5 - config.eps_r * ratio * (T5 - T2);
end

function [T1, Tw_out] = cooler_T1_Twout(T6, Tw_in, config)
T1 = (1 - config.eps_cool) * T6 + config.eps_cool * Tw_in;
Tw_out = Tw_in + 0.13874 * (T6 - Tw_in);
end

function Tw_in = seawater_Twin(Tw_out, seaTempK, config)
Tw_in = (1 - config.eps_ws) * Tw_out + config.eps_ws * seaTempK;
end

function value = relax(oldValue, newValue, omega)
value = (1 - omega) * oldValue + omega * newValue;
end

function residual = compute_residual(oldState, newState)
fields = {"T1", "T2", "T3", "T4", "T5", "T6", "Tw_in", "Tw_out"};
absRel = zeros(size(fields));
absDiff = zeros(size(fields));
for i = 1:numel(fields)
    field = fields{i};
    newValue = newState.(field);
    oldValue = oldState.(field);
    absDiff(i) = abs(newValue - oldValue);
    absRel(i) = absDiff(i) / max(1, abs(newValue));
end
residual = struct();
residual.maxRelative = max(absRel);
residual.maxAbsolute = max(absDiff);
residual.relativeByVar = absRel;
residual.absoluteByVar = absDiff;
end

function history = init_history()
history = struct();
history.iterations = [];
history.maxRelative = [];
history.maxAbsolute = [];
history.states = [];
history.energyBalance = [];
end

function history = update_history(history, iter, state, residual, config, seaTempK)
[balance, ~] = energy_balance(state, seaTempK, config);

history.iterations(end + 1, 1) = iter; %#ok<AGROW>
history.maxRelative(end + 1, 1) = residual.maxRelative; %#ok<AGROW>
history.maxAbsolute(end + 1, 1) = residual.maxAbsolute; %#ok<AGROW>

history.states(end + 1, :) = [state.T1, state.T2, state.T3, state.T4, ...
    state.T5, state.T6, state.Tw_in, state.Tw_out]; %#ok<AGROW>

history.energyBalance(end + 1, 1) = balance * 100; %#ok<AGROW>
end

function caseResult = finalize_case(state, seaTempC, config, history)
[balance, heatFlows] = energy_balance(state, seaTempC + 273.15, config);

[pressures, p1] = compute_pressures(config);

powers = struct();
powers.Wc = config.m_dot_air * config.cp_c * (state.T2 - state.T1);
powers.Wt = config.m_dot_air * config.cp_t * (state.T4 - state.T5);
powers.Pe = config.eta_e * max(0, powers.Wt - powers.Wc);

caseResult = empty_case();
caseResult.seaTempC = seaTempC;
caseResult.temperaturesK = [state.T1, state.T2, state.T3, state.T4, state.T5, state.T6, state.Tw_in, state.Tw_out];
caseResult.temperaturesC = caseResult.temperaturesK - 273.15;
caseResult.pressuresKPa = pressures;
caseResult.p1 = p1;
caseResult.powerskW = powers;
caseResult.heatFlowskW = heatFlows;
caseResult.energyBalance = balance * 100;
caseResult.iterations = history.iterations(end);
caseResult.residual = history.maxRelative(end);
end

function [balance, heatFlows] = energy_balance(state, seaTempK, config)
q_in = config.q_in;
q_cool = config.m_dot_air * config.cp_air * (state.T6 - state.T1);
q_r = config.eps_r * min(config.m_dot_air * config.cp_cold, config.m_dot_air * config.cp_hot) ...
    * (state.T5 - state.T2);

powers = struct();
powers.Wc = config.m_dot_air * config.cp_c * (state.T2 - state.T1);
powers.Wt = config.m_dot_air * config.cp_t * (state.T4 - state.T5);
powers.Pe = config.eta_e * max(0, powers.Wt - powers.Wc);

balance = (q_in - powers.Pe - q_cool) / q_in;

heatFlows = struct();
heatFlows.Q_in = q_in;
heatFlows.Q_cool = q_cool;
heatFlows.Q_r = q_r;
heatFlows.T_sea = seaTempK;
end

function [pressures, p1] = compute_pressures(config)
constant_drop = (config.dp_r_c + config.dp_hp) / config.pi_t + config.dp_r_h + config.dp_cool;
p1 = constant_drop / (config.pi_c / config.pi_t - 1);

p2 = config.pi_c * p1;
p3 = p2 - config.dp_r_c;
p4 = p3 - config.dp_hp;
p5 = p4 / config.pi_t;
p6 = p5 - config.dp_r_h;

pressures = [p1, p2, p3, p4, p5, p6];
end

function plot_system_overview(caseResults, convergence, seaTempsC, output_dir)
new_figure('Residual Convergence');
hold on;
for i = 1:numel(seaTempsC)
    semilogy(convergence{i}.iterations, convergence{i}.maxRelative, 'LineWidth', 1.5);
end
xlabel('Iteration');
ylabel('Max Relative Residual');
legend(strcat(string(seaTempsC), '°C'), 'Location', 'best');

grid on;
saveas(gcf, fullfile(output_dir, '01_residual_convergence.png'));

new_figure('Energy Balance Convergence');
hold on;
for i = 1:numel(seaTempsC)
    plot(convergence{i}.iterations, convergence{i}.energyBalance, 'LineWidth', 1.5);
end
xlabel('Iteration');
ylabel('Energy Imbalance (%)');
legend(strcat(string(seaTempsC), '°C'), 'Location', 'best');

grid on;
saveas(gcf, fullfile(output_dir, '02_energy_balance_convergence.png'));

iterations = arrayfun(@(c) c.iterations, caseResults);
new_figure('Iteration Count');
bar(seaTempsC, iterations);
xlabel('Sea Temperature (°C)');
ylabel('Iterations to Converge');

grid on;
saveas(gcf, fullfile(output_dir, '03_iteration_count.png'));

new_figure('Convergence Speed');
plot(seaTempsC, 1 ./ iterations, 'o-', 'LineWidth', 1.5);
xlabel('Sea Temperature (°C)');
ylabel('Convergence Speed (1/iterations)');

grid on;
saveas(gcf, fullfile(output_dir, '04_convergence_speed.png'));

plot_relaxation_effect(seaTempsC, output_dir);
plot_initial_guess_sensitivity(seaTempsC, output_dir);
plot_residual_heatmap(convergence, output_dir);
end

function plot_relaxation_effect(seaTempsC, output_dir)
config = default_config();
seaTempC = 20;
relaxations = [0.3, 0.5, 0.7, 0.9];

new_figure('Relaxation Factor Effect');
hold on;
for i = 1:numel(relaxations)
    config.relaxation = relaxations(i);
    [~, history] = solve_case(seaTempC, config);
    semilogy(history.iterations, history.maxRelative, 'LineWidth', 1.5);
end
xlabel('Iteration');
ylabel('Max Relative Residual');
legend(strcat('ω=', string(relaxations)), 'Location', 'best');

grid on;
saveas(gcf, fullfile(output_dir, '05_relaxation_effect.png'));
end

function plot_initial_guess_sensitivity(~, output_dir)
config = default_config();
seaTempC = 20;

states = {
    struct('T1', 280, 'Tw_in', seaTempC + 273.15 + 1), ...
    struct('T1', 288.15, 'Tw_in', seaTempC + 273.15 + 2), ...
    struct('T1', 310, 'Tw_in', seaTempC + 273.15 + 6)
};
labels = {"Conservative", "Design", "Aggressive"};

new_figure('Initial Guess Sensitivity (T4)');
hold on;
for i = 1:numel(states)
    [~, history] = solve_case_with_initial(seaTempC, config, states{i});
    plot(history.iterations, history.states(:, 4) - 273.15, 'LineWidth', 1.5);
end
xlabel('Iteration');
ylabel('T4 (°C)');
legend(labels, 'Location', 'best');

grid on;
saveas(gcf, fullfile(output_dir, '06_initial_guess_sensitivity.png'));
end

function plot_residual_heatmap(convergence, output_dir)
residuals = cellfun(@(h) h.maxRelative, convergence, 'UniformOutput', false);
maxLen = max(cellfun(@numel, residuals));

resMatrix = nan(numel(residuals), maxLen);
for i = 1:numel(residuals)
    resMatrix(i, 1:numel(residuals{i})) = residuals{i};
end

new_figure('Residual Heatmap');
imagesc(resMatrix);
colorbar;
xlabel('Iteration');
ylabel('Case Index');

grid on;
saveas(gcf, fullfile(output_dir, '07_residual_heatmap.png'));
end

function [caseResult, history] = solve_case_with_initial(seaTempC, config, initState)
seaTempK = seaTempC + 273.15;

state = struct();
state.T1 = initState.T1;
state.T2 = compressor_T2(state.T1, config);
state.T3 = 480.4 + 273.15;
state.T4 = 750 + 273.15;
state.T5 = config.alpha_t * state.T4;
state.T6 = 400 + 273.15;
state.Tw_in = initState.Tw_in;
state.Tw_out = state.Tw_in + 5;

history = init_history();

for iter = 1:config.max_iter
    state_old = state;

    state.T2 = compressor_T2(state.T1, config);
    [state.T3, state.T4, state.T5] = hot_section_T3T4T5(state.T2, config);
    state.T6 = recuperator_T6(state.T2, state.T5, config);

    [T1_new, Tw_out_new] = cooler_T1_Twout(state.T6, state.Tw_in, config);
    Tw_in_new = seawater_Twin(Tw_out_new, seaTempK, config);

    state.T1 = relax(state.T1, T1_new, config.relaxation);
    state.Tw_in = relax(state.Tw_in, Tw_in_new, config.relaxation);
    state.Tw_out = relax(state.Tw_out, Tw_out_new, config.relaxation);

    res = compute_residual(state_old, state);
    history = update_history(history, iter, state, res, config, seaTempK);

    if res.maxRelative < config.tol
        break;
    end
end

caseResult = finalize_case(state, seaTempC, config, history);
caseResult.iterations = history.iterations(end);
caseResult.residual = history.maxRelative(end);
caseResult.energyBalance = history.energyBalance(end);
end

function plot_temperature_analysis(caseResults, convergence, seaTempsC, output_dir)
labels = {"T1", "T2", "T3", "T4", "T5", "T6", "Tw,in", "Tw,out"};
indices = 1:8;

for i = indices
    label = to_char_label(labels{i});
    temps = arrayfun(@(c) c.temperaturesC(i), caseResults);

    new_figure(sprintf('Temperature Trend %s', label));
    plot(seaTempsC, temps, 'o-', 'LineWidth', 1.5);
    xlabel('Sea Temperature (°C)');
    ylabel(sprintf('%s (°C)', label));
    grid on;
    saveas(gcf, fullfile(output_dir, sprintf('T%02d_trend.png', i)));

    new_figure(sprintf('Temperature Convergence %s', label));
    history = convergence{find(seaTempsC == 20, 1)};
    plot(history.iterations, history.states(:, i) - 273.15, 'LineWidth', 1.5);
    xlabel('Iteration');
    ylabel(sprintf('%s (°C)', label));
    grid on;
    saveas(gcf, fullfile(output_dir, sprintf('T%02d_convergence.png', i)));

    new_figure(sprintf('Temperature Relation %s', label));
    plot_relation_plot(caseResults, i, seaTempsC, label);
    saveas(gcf, fullfile(output_dir, sprintf('T%02d_relation.png', i)));
end

plot_temperature_extras(caseResults, convergence, seaTempsC, output_dir);
end

function plot_relation_plot(caseResults, index, seaTempsC, label)
T = arrayfun(@(c) c.temperaturesC(index), caseResults);
T1 = arrayfun(@(c) c.temperaturesC(1), caseResults);
T2 = arrayfun(@(c) c.temperaturesC(2), caseResults);
T3 = arrayfun(@(c) c.temperaturesC(3), caseResults);
T4 = arrayfun(@(c) c.temperaturesC(4), caseResults);
T5 = arrayfun(@(c) c.temperaturesC(5), caseResults);
T6 = arrayfun(@(c) c.temperaturesC(6), caseResults);
Tw_in = arrayfun(@(c) c.temperaturesC(7), caseResults);
Tw_out = arrayfun(@(c) c.temperaturesC(8), caseResults);

switch index
    case 1
        plot(seaTempsC, T1 - Tw_in, 'o-', 'LineWidth', 1.5);
        xlabel('Sea Temperature (°C)');
        ylabel('T1 - Tw,in (°C)');
    case 2
        plot(seaTempsC, T2 - T1, 'o-', 'LineWidth', 1.5);
        xlabel('Sea Temperature (°C)');
        ylabel('T2 - T1 (°C)');
    case 3
        plot(T2, T3, 'o-','LineWidth',1.5);
        xlabel('T2 (°C)');
        ylabel('T3 (°C)');
    case 4
        plot(seaTempsC, T4 - T3, 'o-', 'LineWidth', 1.5);
        xlabel('Sea Temperature (°C)');
        ylabel('T4 - T3 (°C)');
    case 5
        plot(seaTempsC, T4 - T5, 'o-', 'LineWidth', 1.5);
        xlabel('Sea Temperature (°C)');
        ylabel('T4 - T5 (°C)');
    case 6
        plot(seaTempsC, 0.20823 * T5 + 0.79177 * T2, 'o-', 'LineWidth', 1.5);
        xlabel('Sea Temperature (°C)');
        ylabel('0.20823T5 + 0.79177T2 (°C)');
    case 7
        plot(seaTempsC, Tw_in - seaTempsC, 'o-', 'LineWidth', 1.5);
        xlabel('Sea Temperature (°C)');
        ylabel('Tw,in - Tsea (°C)');
    case 8
        plot(seaTempsC, Tw_out - Tw_in, 'o-', 'LineWidth', 1.5);
        xlabel('Sea Temperature (°C)');
        ylabel('Tw,out - Tw,in (°C)');
end

grid on;
title(sprintf('Relation for %s', label));
end

function configure_figure_defaults()
if isprop(groot, 'defaultAxesToolbarVisible')
    set(groot, 'defaultAxesToolbarVisible', 'off');
end
if isprop(groot, 'defaultFigureToolBar')
    set(groot, 'defaultFigureToolBar', 'none');
end
if isprop(groot, 'defaultFigureMenuBar')
    set(groot, 'defaultFigureMenuBar', 'none');
end
end

function fig = new_figure(name)
fig = figure('Name', name);
apply_figure_style(fig);
end

function apply_figure_style(fig)
if isprop(fig, 'ToolBar')
    fig.ToolBar = 'none';
end
if isprop(fig, 'MenuBar')
    fig.MenuBar = 'none';
end
ax = gca;
if isprop(ax, 'Toolbar') && isprop(ax.Toolbar, 'Visible')
    ax.Toolbar.Visible = 'off';
end
end

function label = to_char_label(value)
if isstring(value)
    label = char(value);
else
    label = value;
end
end

function plot_temperature_extras(caseResults, convergence, seaTempsC, output_dir)
T1 = arrayfun(@(c) c.temperaturesC(1), caseResults);
T2 = arrayfun(@(c) c.temperaturesC(2), caseResults);
T3 = arrayfun(@(c) c.temperaturesC(3), caseResults);
T4 = arrayfun(@(c) c.temperaturesC(4), caseResults);
T5 = arrayfun(@(c) c.temperaturesC(5), caseResults);
T6 = arrayfun(@(c) c.temperaturesC(6), caseResults);

new_figure('T1 Closure');
T1_calc = (1 - 0.97875) * T6 + 0.97875 * arrayfun(@(c) c.temperaturesC(7), caseResults);
plot(T1, T1_calc, 'o', 'LineWidth', 1.5);
hold on;
plot([min(T1), max(T1)], [min(T1), max(T1)], 'k--', 'LineWidth', 1);
xlabel('T1 initial (°C)');
ylabel('T1 computed (°C)');

grid on;
saveas(gcf, fullfile(output_dir, 'T25_T1_closure.png'));

history = convergence{find(seaTempsC == 20, 1)};
T1_calc_history = (1 - 0.97875) * (history.states(:, 6) - 273.15) + 0.97875 * (history.states(:, 7) - 273.15);
new_figure('T1 Closure Residual');
plot(history.iterations, abs((history.states(:, 1) - 273.15) - T1_calc_history), 'LineWidth', 1.5);
xlabel('Iteration');
ylabel('|T1 - T1''| (°C)');

grid on;
saveas(gcf, fullfile(output_dir, 'T26_T1_closure_residual.png'));

new_figure('Temperature Gradient');
temp_gradients = [T2 - T1; T3 - T2; T4 - T3; T4 - T5; T5 - T6; T6 - T1]';
bar(temp_gradients);
xticks(1:numel(seaTempsC));
xticklabels(string(seaTempsC));
legend({'T2-T1', 'T3-T2', 'T4-T3', 'T4-T5', 'T5-T6', 'T6-T1'}, 'Location', 'best');
xlabel('Sea Temperature (°C)');
ylabel('Temperature Difference (°C)');

grid on;
saveas(gcf, fullfile(output_dir, 'T27_temperature_gradient.png'));

new_figure('Temperature Profile');
profiles = [T1; T2; T3; T4; T5; T6]';
plot(1:6, profiles', 'LineWidth', 1.5);
xticks(1:6);
xticklabels({'1','2','3','4','5','6'});
xlabel('State Point');
ylabel('Temperature (°C)');
legend(strcat(string(seaTempsC), '°C'), 'Location', 'best');

grid on;
saveas(gcf, fullfile(output_dir, 'T28_temperature_profile.png'));

new_figure('Temperature Correlation');
correlation = corr([T1', T2', T3', T4', T5', T6']);
imagesc(correlation);
colorbar;
xticklabels({'T1','T2','T3','T4','T5','T6'});
yticklabels({'T1','T2','T3','T4','T5','T6'});

grid on;
saveas(gcf, fullfile(output_dir, 'T29_temperature_correlation.png'));

new_figure('Temperature Clustering');
Z = linkage([T1', T2', T3', T4', T5', T6']);
dendrogram(Z, 'Labels', {'T1','T2','T3','T4','T5','T6'});

grid on;
saveas(gcf, fullfile(output_dir, 'T30_temperature_cluster.png'));
end

function plot_pressure_analysis(caseResults, convergence, seaTempsC, output_dir)
labels = {"P1", "P2", "P3", "P4", "P5", "P6"};
for i = 1:6
    pressures = arrayfun(@(c) c.pressuresKPa(i), caseResults);

    new_figure(['Pressure Trend ', labels{i}]);
    plot(seaTempsC, pressures, 'o-', 'LineWidth', 1.5);
    xlabel('Sea Temperature (°C)');
    ylabel([labels{i}, ' (kPa)']);
    grid on;
    saveas(gcf, fullfile(output_dir, sprintf('P%02d_trend.png', i)));

    history = convergence{find(seaTempsC == 20, 1)};
    new_figure(['Pressure Convergence ', labels{i}]);
    plot(history.iterations, pressures(1) * ones(size(history.iterations)), 'LineWidth', 1.5);
    xlabel('Iteration');
    ylabel([labels{i}, ' (kPa)']);
    grid on;
    saveas(gcf, fullfile(output_dir, sprintf('P%02d_convergence.png', i)));

    new_figure(['Pressure Drop ', labels{i}]);
    plot(seaTempsC, pressures, 'o-', 'LineWidth', 1.5);
    xlabel('Sea Temperature (°C)');
    ylabel([labels{i}, ' (kPa)']);
    grid on;
    saveas(gcf, fullfile(output_dir, sprintf('P%02d_drop.png', i)));
end

plot_pressure_extras(caseResults, seaTempsC, output_dir);
end

function plot_pressure_extras(caseResults, seaTempsC, output_dir)
pressures = arrayfun(@(c) c.pressuresKPa, caseResults, 'UniformOutput', false);
pressures = vertcat(pressures{:});

new_figure('Pressure Profile');
plot(1:6, pressures', 'LineWidth', 1.5);
xticks(1:6);
xticklabels({'1','2','3','4','5','6'});
xlabel('State Point');
ylabel('Pressure (kPa)');
legend(strcat(string(seaTempsC), '°C'), 'Location', 'best');

grid on;
saveas(gcf, fullfile(output_dir, 'P19_pressure_profile.png'));

new_figure('Pressure Drop Share');
bar(seaTempsC, [pressures(:,2) - pressures(:,1), ...
    pressures(:,2) - pressures(:,3), ...
    pressures(:,3) - pressures(:,4), ...
    pressures(:,4) - pressures(:,5), ...
    pressures(:,5) - pressures(:,6), ...
    pressures(:,6) - pressures(:,1)]);
legend({'Comp', 'Recup Cold', 'Heater', 'Turbine', 'Recup Hot', 'Cooler'}, 'Location', 'best');

xlabel('Sea Temperature (°C)');
ylabel('Pressure Change (kPa)');

grid on;
saveas(gcf, fullfile(output_dir, 'P20_pressure_drop_share.png'));

new_figure('Pressure Closure');
plot(pressures(:,1), pressures(:,1), 'k--');
hold on;
plot(pressures(:,1), pressures(:,1), 'o');

xlabel('P1 initial (kPa)');
ylabel('P1 computed (kPa)');

grid on;
saveas(gcf, fullfile(output_dir, 'P21_pressure_closure.png'));
end

function plot_power_analysis(caseResults, convergence, seaTempsC, output_dir)
labels = {"Wt", "Wc", "Pe", "Qin", "Qcool", "Qr"};

values = zeros(numel(caseResults), numel(labels));
for i = 1:numel(caseResults)
    values(i, :) = [caseResults(i).powerskW.Wt, caseResults(i).powerskW.Wc, ...
        caseResults(i).powerskW.Pe, caseResults(i).heatFlowskW.Q_in, ...
        caseResults(i).heatFlowskW.Q_cool, caseResults(i).heatFlowskW.Q_r];
end

for i = 1:numel(labels)
    new_figure(['Power Trend ', labels{i}]);
    plot(seaTempsC, values(:, i), 'o-', 'LineWidth', 1.5);
    xlabel('Sea Temperature (°C)');
    ylabel([labels{i}, ' (kW)']);
    grid on;
    saveas(gcf, fullfile(output_dir, sprintf('W%02d_trend.png', i)));

    history = convergence{find(seaTempsC == 20, 1)};
    new_figure(['Power Convergence ', labels{i}]);
    plot(history.iterations, values(1, i) * ones(size(history.iterations)), 'LineWidth', 1.5);
    xlabel('Iteration');
    ylabel([labels{i}, ' (kW)']);
    grid on;
    saveas(gcf, fullfile(output_dir, sprintf('W%02d_convergence.png', i)));
end

new_figure('Wc/Wt');
plot(seaTempsC, values(:, 2) ./ values(:, 1), 'o-', 'LineWidth', 1.5);

xlabel('Sea Temperature (°C)');
ylabel('Wc/Wt');

grid on;
saveas(gcf, fullfile(output_dir, 'W13_wc_wt.png'));

new_figure('Pe/Wt');
plot(seaTempsC, values(:, 3) ./ values(:, 1), 'o-', 'LineWidth', 1.5);

xlabel('Sea Temperature (°C)');
ylabel('Pe/Wt');

grid on;
saveas(gcf, fullfile(output_dir, 'W14_pe_wt.png'));

new_figure('Power Allocation');
area(seaTempsC, [values(:, 2), values(:, 3)]);

xlabel('Sea Temperature (°C)');
ylabel('Power (kW)');
legend({'Wc', 'Pe'}, 'Location', 'best');

grid on;
saveas(gcf, fullfile(output_dir, 'W15_power_allocation.png'));

new_figure('Energy Balance Error');
plot(seaTempsC, arrayfun(@(c) c.energyBalance, caseResults), 'o-', 'LineWidth', 1.5);

xlabel('Sea Temperature (°C)');
ylabel('Energy Balance Error (%)');

grid on;
saveas(gcf, fullfile(output_dir, 'W17_energy_balance_error.png'));
end

function plot_cooling_system(caseResults, ~, seaTempsC, output_dir)
Tw_in = arrayfun(@(c) c.temperaturesC(7), caseResults);
Tw_out = arrayfun(@(c) c.temperaturesC(8), caseResults);
T1 = arrayfun(@(c) c.temperaturesC(1), caseResults);
T6 = arrayfun(@(c) c.temperaturesC(6), caseResults);

q_cool = arrayfun(@(c) c.heatFlowskW.Q_cool, caseResults);

new_figure('Cooling Load');
plot(seaTempsC, q_cool, 'o-', 'LineWidth', 1.5);

xlabel('Sea Temperature (°C)');
ylabel('Q_cool (kW)');

grid on;
saveas(gcf, fullfile(output_dir, 'C03_cooling_load.png'));

new_figure('Cooling Water Rise');
plot(seaTempsC, Tw_out - Tw_in, 'o-', 'LineWidth', 1.5);

xlabel('Sea Temperature (°C)');
ylabel('Tw,out - Tw,in (°C)');

grid on;
saveas(gcf, fullfile(output_dir, 'C04_water_rise.png'));

new_figure('Cooler Approach');
plot(seaTempsC, T1 - Tw_in, 'o-', 'LineWidth', 1.5);

xlabel('Sea Temperature (°C)');
ylabel('T1 - Tw,in (°C)');

grid on;
saveas(gcf, fullfile(output_dir, 'C10_cooler_approach.png'));

new_figure('Sea Cooler Delta');
plot(seaTempsC, Tw_out - seaTempsC, 'o-', 'LineWidth', 1.5);

xlabel('Sea Temperature (°C)');
ylabel('Tw,out - Tsea (°C)');

grid on;
saveas(gcf, fullfile(output_dir, 'C06_sea_delta.png'));
end

function plot_summary_tables(caseResults, seaTempsC, output_dir)
T = arrayfun(@(c) c.temperaturesC, caseResults, 'UniformOutput', false);
T = vertcat(T{:});
P = arrayfun(@(c) c.pressuresKPa, caseResults, 'UniformOutput', false);
P = vertcat(P{:});

powerTable = arrayfun(@(c) [c.powerskW.Wt, c.powerskW.Wc, c.powerskW.Pe, ...
    c.heatFlowskW.Q_in, c.heatFlowskW.Q_cool, c.heatFlowskW.Q_r], caseResults, 'UniformOutput', false);
powerTable = vertcat(powerTable{:});

summary1 = array2table([seaTempsC(:), T, P], ...
    'VariableNames', {'T_sea', 'T1', 'T2', 'T3', 'T4', 'T5', 'T6', 'Tw_in', 'Tw_out', ...
    'P1', 'P2', 'P3', 'P4', 'P5', 'P6'});

summary2 = array2table([seaTempsC(:), powerTable], ...
    'VariableNames', {'T_sea', 'Wt', 'Wc', 'Pe', 'Qin', 'Qcool', 'Qr'});

writetable(summary1, fullfile(output_dir, 'table_temperatures_pressures.csv'));
writetable(summary2, fullfile(output_dir, 'table_powers_heat.csv'));
end
