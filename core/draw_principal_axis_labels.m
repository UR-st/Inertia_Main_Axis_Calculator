function draw_principal_axis_labels(result, xe, ye, ze, xh, yh, zh)
    max_extent = max(abs([xe(:); ye(:); ze(:); xh(:); yh(:); zh(:)]));
    axis_len = 1.1 * max_extent;
    label_scale = 1.18 * max_extent;

    colors = [0.0, 0.5, 0.0; 0.85, 0.45, 0.0; 0.7, 0.0, 0.0];
    labels = {'Min inertia axis', 'Mid inertia axis', 'Max inertia axis'};

    for i = 1:3
        if i == 1
            dir = [1; 0; 0];
        elseif i == 2
            dir = [0; 1; 0];
        else
            dir = [0; 0; 1];
        end

        quiver3(0, 0, 0, axis_len * dir(1), axis_len * dir(2), axis_len * dir(3), ...
            0, '--', 'Color', colors(i, :), 'LineWidth', 1.5, 'MaxHeadSize', 0.4);
        text(label_scale * dir(1), label_scale * dir(2), label_scale * dir(3), [' ' labels{i}], ...
            'Color', colors(i, :), 'FontWeight', 'bold');
    end
end
