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
