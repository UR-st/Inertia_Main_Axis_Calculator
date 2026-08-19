function main_moment_of_inertia()
    close all;
    clearvars -except ans;
    clc;

    output_dir = create_output_dir();
    diary_path = fullfile(output_dir, 'console.txt');
    diary(diary_path);
    cleanup_obj = onCleanup(@() finalize_output_capture(output_dir)); %#ok<NASGU>

    fprintf('Output directory: %s\n', output_dir);

    configs = config1();

    % configs = config2();
    % configs = [config1(), config2()];

    clear results;

    for i = 1:length(configs)
        results(i) = analyze_structure(configs(i));
    end

    print_consolidated_results(results);

    for i = 1:length(results)
        plot_principal_axes(results(i).name, results(i).I_tensor, results(i).parts);
    end

    settings = polhode_settings();
    run_polhode_scenarios(results, settings.scenarios, settings.t_final, settings.num_points);
end

function run_polhode_scenarios(results, scenarios, t_final, num_points)
    for i = 1:numel(scenarios)
        run_polhode_scenario(results, scenarios(i), t_final, num_points, i);
    end
end

function run_polhode_scenario(results, scenario, t_final, num_points, scenario_idx)
    source_result = find_result_by_name(results, scenario.source);
    target_result = find_result_by_name(results, scenario.target);
    scenario = normalize_scenario(scenario);

    [omega_body, axis_vector, axis_column, axis_label] = build_body_rate_from_axis(source_result, scenario.axis, scenario.omega_norm);

    fprintf('\n================ Polhode Scenario %d ================\n', scenario_idx);
    fprintf('Source body    : %s\n', scenario.source);
    fprintf('Target body    : %s\n', scenario.target);
    fprintf('Axis selection : %s\n', axis_label);
    fprintf('Omega norm     : %.6f rad/s\n', scenario.omega_norm);
    fprintf('Axis vector    : [%.6f, %.6f, %.6f]\n', axis_vector);
    fprintf('Applied omega  : [%.6f, %.6f, %.6f]\n', omega_body);
    fprintf('Axis column idx: %d\n', axis_column);
    fprintf('Dissipation    : %s\n', string(scenario.dissipation));
    fprintf('Damping coeff  : [%.6e, %.6e, %.6e]\n', scenario.damping);
    fprintf('=====================================================\n');

    source_polhode = cal_polhode(source_result, omega_body, ...
        't_final', t_final, 'num_points', num_points, 'plot', false, ...
        'dissipation', scenario.dissipation, 'damping', scenario.damping);
    target_polhode = cal_polhode(target_result, omega_body, ...
        't_final', t_final, 'num_points', num_points, 'plot', false, ...
        'dissipation', scenario.dissipation, 'damping', scenario.damping);

    plot_single_polhode_case(source_polhode, scenario, scenario_idx, sprintf('source=%s, target=%s', scenario.source, scenario.target));

    if ~strcmp(source_result.name, target_result.name)
        plot_single_polhode_case(target_polhode, scenario, scenario_idx, sprintf('applied from %s to %s', scenario.source, scenario.target));
    end
end

function scenario = normalize_scenario(scenario)
    if ~isfield(scenario, 'dissipation')
        scenario.dissipation = false;
    end
    if ~isfield(scenario, 'damping')
        scenario.damping = [0, 0, 0];
    end
    scenario.damping = reshape(double(scenario.damping), 1, []);
    if numel(scenario.damping) == 1
        scenario.damping = repmat(scenario.damping, 1, 3);
    end
    if numel(scenario.damping) ~= 3
        error('Scenario damping must be scalar or 3-element vector.');
    end
end

function result = find_result_by_name(results, body_name)
    idx = find(strcmp({results.name}, body_name), 1);
    if isempty(idx)
        error('Configuration (%s) was not found.', body_name);
    end
    result = results(idx);
end

function [omega_body, axis_vector, axis_column, axis_label] = build_body_rate_from_axis(source_result, axis_name, omega_norm)
    switch lower(axis_name)
        case 'min'
            axis_column = 1;
            axis_label = 'minimum principal inertia axis';
        case 'mid'
            axis_column = 2;
            axis_label = 'intermediate principal inertia axis';
        case 'max'
            axis_column = 3;
            axis_label = 'maximum principal inertia axis';
        otherwise
            error('Unsupported axis selection: %s. Use min, mid, or max.', axis_name);
    end

    axis_vector = source_result.V(:, axis_column);
    omega_body = omega_norm * axis_vector;
end

function plot_single_polhode_case(result, scenario, scenario_idx, subtitle_text)
    [xe, ye, ze] = make_energy_ellipsoid(result, 50);
    [xh, yh, zh] = make_angular_momentum_ellipsoid(result, 50);

    figure('Name', sprintf('Polhode Scenario %d: %s', scenario_idx, result.name), 'Color', 'w');
    hold on;
    surf(xe, ye, ze, 'FaceAlpha', 0.18, 'EdgeColor', 'none', 'FaceColor', [0.2, 0.5, 0.9]);
    surf(xh, yh, zh, 'FaceAlpha', 0.14, 'EdgeColor', 'none', 'FaceColor', [0.95, 0.6, 0.2]);
    plot3(result.omega_principal(:, 1), result.omega_principal(:, 2), result.omega_principal(:, 3), ...
        'k-', 'LineWidth', 2.0);
    plot3(result.omega0_principal(1), result.omega0_principal(2), result.omega0_principal(3), ...
        'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 6);
    draw_principal_axis_labels(result, xe, ye, ze, xh, yh, zh);
    axis equal;
    grid on;
    xlabel('omega_1 [rad/s]');
    ylabel('omega_2 [rad/s]');
    zlabel('omega_3 [rad/s]');
    title(sprintf('Scenario %d: %s, axis=%s, |omega|=%.3f', ...
        scenario_idx, result.name, scenario.axis, scenario.omega_norm));
    subtitle(sprintf('%s, dissipation=%s', subtitle_text, string(scenario.dissipation)));
    legend({'Energy ellipsoid', 'Angular momentum ellipsoid', 'Polhode', 'Initial omega'}, 'Location', 'best');
    view(40, 24);
end

function output_dir = create_output_dir()
    base_dir = fileparts(fileparts(mfilename('fullpath')));
    output_root = fullfile(base_dir, 'output');
    if ~exist(output_root, 'dir')
        mkdir(output_root);
    end

    timestamp = char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'));
    output_dir = fullfile(output_root, timestamp);
    mkdir(output_dir);
end

function finalize_output_capture(output_dir)
    save_all_figures(output_dir);
    if strcmp(get(0, 'Diary'), 'on')
        diary off;
    end
    fprintf('Saved outputs to: %s\n', output_dir);
end

function save_all_figures(output_dir)
    figs = findall(groot, 'Type', 'figure');
    if isempty(figs)
        return;
    end

    fig_numbers = arrayfun(@(f) f.Number, figs);
    [~, order] = sort(fig_numbers);
    figs = figs(order);

    for i = 1:numel(figs)
        fig = figs(i);
        fig_name = get(fig, 'Name');
        if isempty(fig_name)
            fig_name = sprintf('figure_%02d', i);
        end
        safe_name = sanitize_filename(fig_name);
        saveas(fig, fullfile(output_dir, [sprintf('%02d_', i) safe_name '.svg']));
    end
end

function safe_name = sanitize_filename(name)
    safe_name = regexprep(char(name), '[<>:"/\\|?*\x00-\x1F]', '_');
    safe_name = regexprep(safe_name, '\s+', '_');
    safe_name = regexprep(safe_name, '_+', '_');
    safe_name = strip(safe_name, '_');
    if isempty(safe_name)
        safe_name = 'figure';
    end
end
