function configs = config1()
    configs = struct('name', {}, 'mode', {}, 'parts', {}, 'I_tensor', {});

    rx = 0.226; ry = 0.226; rz = 0.454;
    r_mimo_x = 0.09; r_mimo_y = 0.3; r_mimo_z = 0.01;
    rho_mimo = 3e3; % [kg/m^3]
    m_mimo = rho_mimo * r_mimo_x * r_mimo_y * r_mimo_z;
    M2 = 1.33 * 16;

    parts_16U = [
        M2,     0,                         0,                         0,                       rx,      ry,      rz;
        m_mimo, (rx / 2 + r_mimo_y / 2),  ry / 4,                    (rz - r_mimo_z) / 2,   r_mimo_y,r_mimo_x,r_mimo_z;
        m_mimo, rx / 4,                   -(ry / 2 + r_mimo_y / 2),  (rz - r_mimo_z) / 2,   r_mimo_x,r_mimo_y,r_mimo_z;
        m_mimo,-rx / 4,                    (ry / 2 + r_mimo_y / 2),  (rz - r_mimo_z) / 2,   r_mimo_x,r_mimo_y,r_mimo_z;
        m_mimo,-(rx / 2 + r_mimo_y / 2), -ry / 4,                    (rz - r_mimo_z) / 2,   r_mimo_y,r_mimo_x,r_mimo_z;
        m_mimo, rx / 4,                    (ry / 2 + r_mimo_y / 2), -(rz - r_mimo_z) / 2,   r_mimo_x,r_mimo_y,r_mimo_z;
        m_mimo, (rx / 2 + r_mimo_y / 2), -ry / 4,                   -(rz - r_mimo_z) / 2,   r_mimo_y,r_mimo_x,r_mimo_z;
        m_mimo,-(rx / 2 + r_mimo_y / 2),  ry / 4,                   -(rz - r_mimo_z) / 2,   r_mimo_y,r_mimo_x,r_mimo_z;
        m_mimo,-rx / 4,                   -(ry / 2 + r_mimo_y / 2), -(rz - r_mimo_z) / 2,   r_mimo_x,r_mimo_y,r_mimo_z
    ];

    parts_8UA = [
        M2 / 2, 0,                         0,                         0,                       rx / 2,  ry,      rz;
        m_mimo, (rx / 2 + r_mimo_y / 2),  ry / 4,                    (rz - r_mimo_z) / 2,   r_mimo_y,r_mimo_x,r_mimo_z;
        m_mimo, rx / 4,                   -(ry / 2 + r_mimo_y / 2),  (rz - r_mimo_z) / 2,   r_mimo_x,r_mimo_y,r_mimo_z;
        m_mimo,-rx / 4,                    (ry / 2 + r_mimo_y / 2),  (rz - r_mimo_z) / 2,   r_mimo_x,r_mimo_y,r_mimo_z;
        m_mimo,-(rx / 2 + r_mimo_y / 2), -ry / 4,                    (rz - r_mimo_z) / 2,   r_mimo_y,r_mimo_x,r_mimo_z;
        ];

    parts_8UB = [
        M2 / 2, 0,                         0,                         0,                       rx / 2,  ry,      rz;
         m_mimo, rx / 4,                    (ry / 2 + r_mimo_y / 2), -(rz - r_mimo_z) / 2,   r_mimo_x,r_mimo_y,r_mimo_z;
        m_mimo, (rx / 2 + r_mimo_y / 2), -ry / 4,                   -(rz - r_mimo_z) / 2,   r_mimo_y,r_mimo_x,r_mimo_z;
        m_mimo,-(rx / 2 + r_mimo_y / 2),  ry / 4,                   -(rz - r_mimo_z) / 2,   r_mimo_y,r_mimo_x,r_mimo_z;
        m_mimo,-rx / 4,                   -(ry / 2 + r_mimo_y / 2), -(rz - r_mimo_z) / 2,   r_mimo_x,r_mimo_y,r_mimo_z
    ];

    configs(1).name = '16U';
    configs(1).mode = 'direct';
    configs(1).parts = parts_16U;
    configs(1).I_tensor = [
        1.51409, 0.00000, 0.00000;
        0.00000, 1.51409, 0.00000;
        0.00000, 0.00000, 0.84619
    ];

    configs(2).name = '8UA';
    configs(2).mode = 'direct';
    configs(2).parts = parts_8UA;
    configs(2).I_tensor = [
        0.31046, 0.00000, 0.00000;
        0.00000, 0.31046, 0.00000;
        0.00000, 0.00000, 0.40892
    ];

    configs(3).name = '8UB';
    configs(3).mode = 'direct';
    configs(3).parts = parts_8UB;
    configs(3).I_tensor = [
        0.39564, 0.00000, 0.00000;
        0.00000, 0.39564, 0.00000;
        0.00000, 0.00000, 0.43727
    ];

    configs(4).name = '8U';
    configs(4).mode = 'direct';
    configs(4).parts = parts_8UA;
    configs(4).I_tensor = [
        0.64363, -0.00015, 0.07067;
       -0.00015, 0.75704, -0.00068;
        0.07067, -0.00068, 0.30968
    ];

    configs(5).name = '4U';
    configs(5).mode = 'direct';
    configs(5).parts = parts_8UA;
    configs(5).I_tensor = [
        0.32182, 0.00016, 0.03499;
        0.00016, 0.32181, -0.03567;
        0.03499, -0.03567, 0.09813
    ];

    configs(6).name = '4UA';
    configs(6).mode = 'direct';
    configs(6).parts = parts_8UA;
    configs(6).I_tensor = [
        0.10167, 0.00919, 0.01714;
        0.00919, 0.15523, 0.01904;
        0.01714, 0.01904, 0.15090
    ];

    configs(7).name = '4UB';
    configs(7).mode = 'direct';
    configs(7).parts = parts_8UB;
    configs(7).I_tensor = [
        0.13797, 0.00933, -0.01750;
        0.00933, 0.19782, -0.01942;
       -0.01750, -0.01942, 0.15878
    ];

    configs(8).name = '2UA';
    configs(8).mode = 'direct';
    configs(8).parts = parts_8UA;
    configs(8).I_tensor = [
        0.03139, 0.00008, 0.01809;
        0.00008, 0.07027, 0.00095;
        0.01809, 0.00095, 0.04867
    ];

    configs(9).name = '2UB';
    configs(9).mode = 'direct';
    configs(9).parts = parts_8UB;
    configs(9).I_tensor = [
        0.04954, 0.00008, 0.01846;
        0.00008, 0.08843, 0.00096;
        0.01846, 0.00096, 0.04947
    ];
end
