function I_total = compute_inertia_tensor(parts)
    I_total = zeros(3, 3);
    for i = 1:size(parts, 1)
        m = parts(i, 1);
        r = parts(i, 2:4)';
        dim = parts(i, 5:7);
        I_local = diag([(1 / 12) * m * (dim(2)^2 + dim(3)^2), ...
                        (1 / 12) * m * (dim(1)^2 + dim(3)^2), ...
                        (1 / 12) * m * (dim(1)^2 + dim(2)^2)]);
        I_total = I_total + (I_local + m * ((r' * r) * eye(3) - (r * r')));
    end
end
