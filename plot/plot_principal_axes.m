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
            if i == 1 && any(strcmp(name, {'8UA', '8UB'}))
                draw_half_16u_body(name, parts(i, 2:7));
            else
                draw_box_part(parts(i, 2:7));
            end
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

function draw_box_part(part)
    x_c = part(1);
    y_c = part(2);
    z_c = part(3);
    L = part(4);
    W = part(5);
    H = part(6);

    vertices = [
        x_c-L/2, y_c-W/2, z_c-H/2;
        x_c+L/2, y_c-W/2, z_c-H/2;
        x_c+L/2, y_c+W/2, z_c-H/2;
        x_c-L/2, y_c+W/2, z_c-H/2;
        x_c-L/2, y_c-W/2, z_c+H/2;
        x_c+L/2, y_c-W/2, z_c+H/2;
        x_c+L/2, y_c+W/2, z_c+H/2;
        x_c-L/2, y_c+W/2, z_c+H/2
    ];

    faces = [
        1 2 3 4;
        5 6 7 8;
        1 2 6 5;
        2 3 7 6;
        3 4 8 7;
        4 1 5 8
    ];

    patch('Vertices', vertices, 'Faces', faces, 'FaceColor', [0.6 0.8 1.0], ...
          'FaceAlpha', 0.4, 'EdgeColor', [0.2 0.2 0.2], 'LineWidth', 0.5);
end

function draw_half_16u_body(name, part)
    x_c = part(1);
    y_c = part(2);
    z_c = part(3);
    L = part(4) * 2;
    W = part(5);
    H = part(6) / 2;

    if strcmp(name, '8UA')
        z_c = z_c + H / 2;
    else
        z_c = z_c - H / 2;
    end

    draw_box_part([x_c, y_c, z_c, L, W, H]);
end
