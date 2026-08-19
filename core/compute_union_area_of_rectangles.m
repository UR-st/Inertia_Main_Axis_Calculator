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
