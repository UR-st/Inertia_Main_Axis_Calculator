function [x, y, z] = make_energy_ellipsoid(result, n)
    a = sqrt(2 * result.energy / result.principal_moments(1));
    b = sqrt(2 * result.energy / result.principal_moments(2));
    c = sqrt(2 * result.energy / result.principal_moments(3));
    [x, y, z] = ellipsoid(0, 0, 0, a, b, c, n);
end
