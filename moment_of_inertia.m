%% Main analysis entry
close all;
clear; clc;

% Load configurations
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

%% ================= Helper functions =================

function res = analyze_structure(config)
    res.name = config.name;

    if strcmp(config.mode, 'compute')
        parts = config.parts;
        if ~isempty(parts)
            total_mass = sum(parts(:, 1));
            CoM = sum(parts(:, 1) .* parts(:, 2:4), 1) / total_mass;
            parts(:, 2:4) = parts(:, 2:4) - CoM;
            res.CoM = CoM;
        else
            res.CoM = [0, 0, 0];
        end
        res.parts = parts;
        res.I_tensor = compute_inertia_tensor(parts);

    elseif strcmp(config.mode, 'direct')
        res.CoM = [0, 0, 0];
        res.parts = config.parts;
        res.I_tensor = config.I_tensor;
    else
        error('Unsupported mode: %s', config.mode);
    end

    if ~isempty(res.parts)
        res.projected_areas = compute_projected_areas(res.parts);
    else
        res.projected_areas = struct( ...
            'plusX', NaN, 'minusX', NaN, ...
            'plusY', NaN, 'minusY', NaN, ...
            'plusZ', NaN, 'minusZ', NaN);
    end

    [V, D] = eig(res.I_tensor);
    [moments, sort_idx] = sort(diag(D));
    V = V(:, sort_idx);
    if det(V) < 0
        V(:, 1) = -V(:, 1);
    end
    C = V';

    res.moments = moments;
    res.V = V;

    theta = asin(-C(1, 3));
    if abs(cos(theta)) < 1e-6
        phi = 0;
        gamma = atan2(-C(2, 1), C(2, 2));
    else
        gamma = atan2(C(1, 2), C(1, 1));
        phi = atan2(C(2, 3), C(3, 3));
    end

    res.phi = phi;
    res.theta = theta;
    res.gamma = gamma;
end

function I_total = compute_inertia_tensor(parts)
    I_total = zeros(3, 3);
    for i = 1:size(parts, 1)
        m = parts(i, 1);
        r = parts(i, 2:4)';
        dim = parts(i, 5:7);
        I_local = diag([(1/12) * m * (dim(2)^2 + dim(3)^2), ...
                        (1/12) * m * (dim(1)^2 + dim(3)^2), ...
                        (1/12) * m * (dim(1)^2 + dim(2)^2)]);
        I_total = I_total + (I_local + m * ((r' * r) * eye(3) - (r * r')));
    end
end

function projected_areas = compute_projected_areas(parts)
    yz_rects = zeros(size(parts, 1), 4);
    xz_rects = zeros(size(parts, 1), 4);
    xy_rects = zeros(size(parts, 1), 4);

    for i = 1:size(parts, 1)
        center = parts(i, 2:4);
        dims = parts(i, 5:7);
        half_dims = dims / 2;

        yz_rects(i, :) = [ ...
            center(2) - half_dims(2), center(2) + half_dims(2), ...
            center(3) - half_dims(3), center(3) + half_dims(3)];
        xz_rects(i, :) = [ ...
            center(1) - half_dims(1), center(1) + half_dims(1), ...
            center(3) - half_dims(3), center(3) + half_dims(3)];
        xy_rects(i, :) = [ ...
            center(1) - half_dims(1), center(1) + half_dims(1), ...
            center(2) - half_dims(2), center(2) + half_dims(2)];
    end

    area_yz = compute_union_area_of_rectangles(yz_rects);
    area_xz = compute_union_area_of_rectangles(xz_rects);
    area_xy = compute_union_area_of_rectangles(xy_rects);

    projected_areas = struct( ...
        'plusX', area_yz, 'minusX', area_yz, ...
        'plusY', area_xz, 'minusY', area_xz, ...
        'plusZ', area_xy, 'minusZ', area_xy);
end

function area = compute_union_area_of_rectangles(rects)
    if isempty(rects)
        area = 0;
        return;
    end

    x_edges = unique(rects(:, 1:2));
    area = 0;

    for i = 1:length(x_edges) - 1
        x_left = x_edges(i);
        x_right = x_edges(i + 1);
        strip_width = x_right - x_left;
        if strip_width <= 0
            continue;
        end

        active = rects(:, 1) < x_right & rects(:, 2) > x_left;
        if ~any(active)
            continue;
        end

        y_intervals = sortrows(rects(active, 3:4), 1);
        covered_length = 0;
        current_start = y_intervals(1, 1);
        current_end = y_intervals(1, 2);

        for j = 2:size(y_intervals, 1)
            next_start = y_intervals(j, 1);
            next_end = y_intervals(j, 2);

            if next_start <= current_end
                current_end = max(current_end, next_end);
            else
                covered_length = covered_length + (current_end - current_start);
                current_start = next_start;
                current_end = next_end;
            end
        end

        covered_length = covered_length + (current_end - current_start);
        area = area + strip_width * covered_length;
    end
end

function print_consolidated_results(results)
    fprintf('==================================================\n');
    fprintf('               Analysis Results\n');
    fprintf('==================================================\n\n');

    fprintf('1. Center of Mass (CoM)\n');
    for i = 1:length(results)
        fprintf(' [%s]\n', results(i).name);
        fprintf('  X: %f, Y: %f, Z: %f\n', results(i).CoM(1), results(i).CoM(2), results(i).CoM(3));
    end
    fprintf('\n');

    fprintf('2. Inertia Tensor in Body Frame [kg m^2]\n');
    for i = 1:length(results)
        fprintf(' [%s]\n', results(i).name);
        for j = 1:3
            fprintf('  %12.6e  %12.6e  %12.6e\n', ...
                results(i).I_tensor(j, 1), results(i).I_tensor(j, 2), results(i).I_tensor(j, 3));
        end
    end
    fprintf('\n');

    fprintf('3. Principal Moments and Axes\n');
    axis_names = {'Minimum', 'Intermediate', 'Maximum'};
    for i = 1:length(results)
        fprintf(' [%s]\n', results(i).name);
        for j = 1:3
            fprintf('  %s : I = %12.6e [kg m^2]\n', axis_names{j}, results(i).moments(j));
            fprintf('      Vector : [ %11.6f, %11.6f, %11.6f ]^T\n', ...
                results(i).V(1, j), results(i).V(2, j), results(i).V(3, j));
        end
    end
    fprintf('\n');

    fprintf('4. Euler Angles from Body to Principal Axes [deg]\n');
    for i = 1:length(results)
        fprintf(' [%s]\n', results(i).name);
        fprintf('  Roll  (phi)   : %f deg\n', rad2deg(results(i).phi));
        fprintf('  Pitch (theta) : %f deg\n', rad2deg(results(i).theta));
        fprintf('  Yaw   (gamma) : %f deg\n', rad2deg(results(i).gamma));
    end
    fprintf('\n');

    fprintf('5. Projected Areas for 6 Directions\n');
    for i = 1:length(results)
        a = results(i).projected_areas;
        fprintf(' [%s]\n', results(i).name);
        fprintf('  +X area: %12.6e [m^2], -X area: %12.6e [m^2]\n', a.plusX, a.minusX);
        fprintf('  +Y area: %12.6e [m^2], -Y area: %12.6e [m^2]\n', a.plusY, a.minusY);
        fprintf('  +Z area: %12.6e [m^2], -Z area: %12.6e [m^2]\n', a.plusZ, a.minusZ);
    end
    fprintf('\n==================================================\n');
end

function plot_principal_axes(name, I_tensor, parts)
    [V, D] = eig(I_tensor);
    [~, idx] = sort(diag(D));
    V = V(:, idx);
    if det(V) < 0
        V(:, 1) = -V(:, 1);
    end

    figure('Name', sprintf('Principal Axes and Structure: %s', name), 'Color', 'w');
    hold on;
    grid on;
    axis equal;
    view(135, 30);
    xlabel('Body X [m]');
    ylabel('Body Y [m]');
    zlabel('Body Z [m]');

    if nargin > 2 && ~isempty(parts)
        for i = 1:size(parts, 1)
            x_c = parts(i, 2);
            y_c = parts(i, 3);
            z_c = parts(i, 4);
            L = parts(i, 5);
            W = parts(i, 6);
            H = parts(i, 7);

            V_box = [
                x_c-L/2, y_c-W/2, z_c-H/2;
                x_c+L/2, y_c-W/2, z_c-H/2;
                x_c+L/2, y_c+W/2, z_c-H/2;
                x_c-L/2, y_c+W/2, z_c-H/2;
                x_c-L/2, y_c-W/2, z_c+H/2;
                x_c+L/2, y_c-W/2, z_c+H/2;
                x_c+L/2, y_c+W/2, z_c+H/2;
                x_c-L/2, y_c+W/2, z_c+H/2
            ];

            F_box = [
                1 2 3 4;
                5 6 7 8;
                1 2 6 5;
                2 3 7 6;
                3 4 8 7;
                4 1 5 8
            ];

            patch('Vertices', V_box, 'Faces', F_box, 'FaceColor', [0.6 0.8 1.0], ...
                  'FaceAlpha', 0.4, 'EdgeColor', [0.2 0.2 0.2], 'LineWidth', 0.5);
        end
    end

    quiver3([0, 0, 0], [0, 0, 0], [0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], ...
        'k--', 'LineWidth', 1);

    axis_len = 0.5;
    if nargin > 2 && ~isempty(parts)
        max_dim = max(max(abs(parts(:, 2:4)) + parts(:, 5:7) / 2));
        axis_len = max(0.5, max_dim * 1.5);
    end

    colors = ['r', 'g', 'b'];
    labels = {'Min', 'Mid', 'Max'};
    for i = 1:3
        vec = V(:, i) * axis_len;
        quiver3(0, 0, 0, vec(1), vec(2), vec(3), colors(i), 'LineWidth', 3, 'MaxHeadSize', 0.5);
        text(vec(1), vec(2), vec(3), sprintf(' %s', labels{i}), 'Color', colors(i), 'FontWeight', 'bold');
    end
    title(sprintf('[%s] Principal Axes and Structure Model', name));
end
