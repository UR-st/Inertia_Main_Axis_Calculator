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
