function [x, y, z] = make_angular_momentum_ellipsoid(result, n)
    a = result.angular_momentum_norm / result.principal_moments(1);
    b = result.angular_momentum_norm / result.principal_moments(2);
    c = result.angular_momentum_norm / result.principal_moments(3);
    [x, y, z] = ellipsoid(0, 0, 0, a, b, c, n);
end
