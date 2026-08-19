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
