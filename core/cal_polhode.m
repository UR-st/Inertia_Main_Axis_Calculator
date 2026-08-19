function result = cal_polhode(I_input, omega0_body, varargin)
%CAL_POLHODE Compute rotational invariants and plot the polhode motion.
%   result = CAL_POLHODE(I_input, omega0_body)
%   result = CAL_POLHODE(result_struct, omega0_body)
%
% Inputs
%   I_input      : 3x3 inertia tensor in the body frame, or a struct with
%                  fields .I_tensor and optional .name.
%   omega0_body  : initial angular velocity [wx; wy; wz] in the body frame
%
% Name-value options
%   't_final'      : final integration time [s], default 300
%   'num_points'   : number of samples, default 3000
%   'plot'         : true to create figures, false to suppress them
%   'dissipation'  : true to enable damping, false for conservative motion
%   'damping'      : scalar or 3-element damping coefficients in principal axes
%
% Outputs
%   result       : struct containing energy, angular momentum, trajectory,
%                  principal moments, and principal-axis-frame histories.

    if nargin < 1 || isempty(I_input)
        configs = config1();
        I_input = configs(1).I_tensor;
    end

    if nargin < 2 || isempty(omega0_body)
        omega0_body = [0.1; 0.2; 1.0];
    end

    opts = parse_inputs(varargin{:});
    [I_body, body_name] = parse_inertia_input(I_input);
    omega0_body = omega0_body(:);

    validateattributes(I_body, {'numeric'}, {'size', [3, 3], 'real', 'finite'});
    validateattributes(omega0_body, {'numeric'}, {'numel', 3, 'real', 'finite'});

    I_body = (I_body + I_body.') / 2;
    [V, D] = eig(I_body);
    [I_principal, idx] = sort(diag(D), 'ascend');
    V = V(:, idx);
    if det(V) < 0
        V(:, 1) = -V(:, 1);
    end

    omega0_principal = V.' * omega0_body;
    H0_body = I_body * omega0_body;
    H0_principal = diag(I_principal) * omega0_principal;
    energy0 = 0.5 * omega0_body.' * I_body * omega0_body;
    H_norm0 = norm(H0_body);

    t = linspace(0, opts.t_final, opts.num_points);
    ode_rhs = @(~, w) euler_equations(w, I_principal, opts.dissipation, opts.damping(:));
    ode_opts = odeset('RelTol', 1e-9, 'AbsTol', 1e-9);
    [t_hist, omega_hist] = ode45(ode_rhs, t, omega0_principal, ode_opts);

    omega_body_hist = (V * omega_hist.').';
    omega_norm_hist = vecnorm(omega_hist, 2, 2);
    omega_norm_hist(omega_norm_hist < eps) = 1;
    spin_axis_hist = omega_hist ./ omega_norm_hist;
    energy_hist = 0.5 * sum((omega_hist.^2) .* reshape(I_principal.', 1, 3), 2);
    H_hist = omega_hist .* reshape(I_principal.', 1, 3);
    H_norm_hist = sqrt(sum(H_hist.^2, 2));

    result = struct();
    result.name = body_name;
    result.I_tensor = I_body;
    result.principal_axes = V;
    result.principal_moments = I_principal;
    result.omega0_body = omega0_body;
    result.omega0_principal = omega0_principal;
    result.energy = energy0;
    result.energy_final = energy_hist(end);
    result.angular_momentum_body = H0_body;
    result.angular_momentum_principal = H0_principal;
    result.angular_momentum_norm = H_norm0;
    result.angular_momentum_norm_final = H_norm_hist(end);
    result.time = t_hist;
    result.omega_principal = omega_hist;
    result.omega_body = omega_body_hist;
    result.spin_axis_principal = spin_axis_hist;
    result.energy_history = energy_hist;
    result.angular_momentum_norm_history = H_norm_hist;
    result.dissipation = opts.dissipation;
    result.damping = opts.damping(:).';

    print_polhode_summary(result);
    if opts.plot
        plot_polhode_surfaces(result);
        plot_spin_axis_trajectory(result);
    end
end

function opts = parse_inputs(varargin)
    opts = struct('t_final', 300, 'num_points', 3000, 'plot', true, 'dissipation', false, 'damping', [0, 0, 0]);
    if mod(numel(varargin), 2) ~= 0
        error('Options must be specified as name-value pairs.');
    end

    for i = 1:2:numel(varargin)
        name = lower(string(varargin{i}));
        value = varargin{i + 1};
        switch name
            case "t_final"
                opts.t_final = value;
            case "num_points"
                opts.num_points = value;
            case "plot"
                opts.plot = logical(value);
            case "dissipation"
                opts.dissipation = logical(value);
            case "damping"
                opts.damping = reshape(double(value), 1, []);
            otherwise
                error('Unknown option: %s', varargin{i});
        end
    end

    if numel(opts.damping) == 1
        opts.damping = repmat(opts.damping, 1, 3);
    end
    if numel(opts.damping) ~= 3
        error('Damping must be scalar or 3-element vector.');
    end
end

function [I_body, body_name] = parse_inertia_input(I_input)
    if isstruct(I_input)
        if ~isfield(I_input, 'I_tensor')
            error('Struct input must contain an I_tensor field.');
        end
        I_body = I_input.I_tensor;
        if isfield(I_input, 'name')
            body_name = I_input.name;
        else
            body_name = 'body';
        end
    else
        I_body = I_input;
        body_name = 'body';
    end
end

function dw = euler_equations(w, I, dissipation, damping)
    I1 = I(1);
    I2 = I(2);
    I3 = I(3);

    dw = zeros(3, 1);
    dw(1) = ((I2 - I3) / I1) * w(2) * w(3);
    dw(2) = ((I3 - I1) / I2) * w(3) * w(1);
    dw(3) = ((I1 - I2) / I3) * w(1) * w(2);

    if dissipation
        dw = dw - damping .* w;
    end
end

function print_polhode_summary(result)
    fprintf('================ Polhode Summary ================\n');
    fprintf('Target body            : %s\n', result.name);
    fprintf('Rotational energy (0)  : %.10f J\n', result.energy);
    fprintf('Rotational energy (f)  : %.10f J\n', result.energy_final);
    fprintf('Angular momentum norm (0): %.10f N m s\n', result.angular_momentum_norm);
    fprintf('Angular momentum norm (f): %.10f N m s\n', result.angular_momentum_norm_final);
    fprintf('Initial omega body     : [%.6f, %.6f, %.6f] rad/s\n', result.omega0_body);
    fprintf('Initial omega principal: [%.6f, %.6f, %.6f] rad/s\n', result.omega0_principal);
    fprintf('Principal moments      : [%.6f, %.6f, %.6f] kg m^2\n', result.principal_moments);
    fprintf('Dissipation enabled    : %s\n', string(result.dissipation));
    fprintf('Damping coeff          : [%.6e, %.6e, %.6e]\n', result.damping);
    fprintf('Energy change          : %.3e\n', result.energy_final - result.energy);
    fprintf('Momentum change        : %.3e\n', result.angular_momentum_norm_final - result.angular_momentum_norm);
    fprintf('=================================================\n');
end

function plot_polhode_surfaces(result)
    [xe, ye, ze] = make_energy_ellipsoid(result, 50);
    [xh, yh, zh] = make_angular_momentum_ellipsoid(result, 50);

    figure('Name', sprintf('Polhode Surfaces: %s', result.name), 'Color', 'w');
    surf(xe, ye, ze, 'FaceAlpha', 0.18, 'EdgeColor', 'none', 'FaceColor', [0.2, 0.5, 0.9]);
    hold on;
    surf(xh, yh, zh, 'FaceAlpha', 0.14, 'EdgeColor', 'none', 'FaceColor', [0.95, 0.6, 0.2]);
    plot3(result.omega_principal(:, 1), result.omega_principal(:, 2), result.omega_principal(:, 3), ...
        'k-', 'LineWidth', 2.0);
    plot3(result.omega0_principal(1), result.omega0_principal(2), result.omega0_principal(3), ...
        'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 6);

    draw_principal_axis_labels(result, xe, ye, ze, xh, yh, zh);

    axis equal;
    grid on;
    xlabel('omega_1 [rad/s]');
    ylabel('omega_2 [rad/s]');
    zlabel('omega_3 [rad/s]');
    title(sprintf('[%s] Energy and Angular-Momentum Ellipsoids with Polhode', result.name));
    legend({'Energy ellipsoid', 'Angular momentum ellipsoid', 'Polhode', 'Initial omega'}, 'Location', 'best');
    view(40, 24);
end

function plot_spin_axis_trajectory(result)
    [x, y, z] = sphere(60);

    figure('Name', sprintf('Spin Axis Trajectory: %s', result.name), 'Color', 'w');
    surf(x, y, z, 'FaceAlpha', 0.08, 'EdgeColor', [0.85, 0.85, 0.85], 'FaceColor', [0.8, 0.8, 0.8]);
    hold on;
    plot3(result.spin_axis_principal(:, 1), result.spin_axis_principal(:, 2), result.spin_axis_principal(:, 3), ...
        'm-', 'LineWidth', 1.8);
    plot3(result.spin_axis_principal(1, 1), result.spin_axis_principal(1, 2), result.spin_axis_principal(1, 3), ...
        'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 6);
    axis equal;
    grid on;
    xlabel('e_1');
    ylabel('e_2');
    zlabel('e_3');
    title(sprintf('[%s] Spin Axis Trajectory in Principal-Axis Frame', result.name));
    legend({'Unit sphere', 'Spin-axis trajectory', 'Initial direction'}, 'Location', 'best');
    view(40, 24);
end
