function configs = config2()
    % --- 1. 複数の初期値（パーツ構成）の定義 ---
    % 構造体配列を使用して、複数の構成を管理します。
    configs = struct('name', {}, 'mode', {}, 'parts', {}, 'I_tensor', {});
    rx = 0.226;ry = 0.226; rz = 0.454;
    r_mimo_x = 0.09; r_mimo_y = 0.3; r_mimo_z = 0.01; 
    rho_mimo = 3*10^3; %[kg/m^3]
    m_mimo = rho_mimo*r_mimo_x*r_mimo_y*r_mimo_z;
    M = 2.7*10^3*rx*ry*rz*0.4
    M2 = 1.33*16
    % 構成1: 16U短辺とじ
    configs(1).name = '16U短辺とじ';
    configs(1).mode = 'compute';
    configs(1).parts = [
        M2,  0,    0,    0,    rx, ry, rz; 
        m_mimo,  (rx/2+r_mimo_y/2), ry/4, (rz-r_mimo_z)/2,    r_mimo_y, r_mimo_x, r_mimo_z;
        m_mimo,  rx/4, -(ry/2+r_mimo_y/2), (rz-r_mimo_z)/2,    r_mimo_x, r_mimo_y, r_mimo_z;
        m_mimo,  -rx/4, (ry/2+r_mimo_y/2), (rz-r_mimo_z)/2,    r_mimo_x, r_mimo_y, r_mimo_z;
        m_mimo,  -(rx/2+r_mimo_y/2), -ry/4, (rz-r_mimo_z)/2,    r_mimo_y, r_mimo_x, r_mimo_z;
        m_mimo,  rx/4, (ry/2+r_mimo_y/2), -(rz-r_mimo_z)/2,    r_mimo_x, r_mimo_y, r_mimo_z;
        m_mimo,  (rx/2+r_mimo_y/2), -ry/4, -(rz-r_mimo_z)/2,    r_mimo_y, r_mimo_x, r_mimo_z;
        m_mimo,  -(rx/2+r_mimo_y/2), ry/4, -(rz-r_mimo_z)/2,    r_mimo_y, r_mimo_x, r_mimo_z;
        m_mimo,  -rx/4, -(ry/2+r_mimo_y/2), -(rz-r_mimo_z)/2,    r_mimo_x, r_mimo_y, r_mimo_z
    ];

    configs(2).I_tensor = [
        0.04920693,  0.00009609,  0.00030431; 
        0.00009609,  0.04733911, -0.00013615; 
        0.00030431, -0.00013615,  0.01052161
    ]; % 計算モードでは空でOK

    % 構成2: 8U短辺とじPX
    configs(2).name = '8U短辺とじPX';
    configs(2).mode = 'compute';
    configs(2).parts = [
        M2/2,  0,    0,    0,    rx/2, ry, rz; 
        m_mimo,  (rx/2+r_mimo_y/2)-rx/4, ry/4, (rz-r_mimo_z)/2,    r_mimo_y, r_mimo_x, r_mimo_z;
        m_mimo,  0.0, -(ry/2+r_mimo_y/2), (rz-r_mimo_z)/2,    r_mimo_x, r_mimo_y, r_mimo_z;
        m_mimo,  0.0, (ry/2+r_mimo_y/2), -(rz-r_mimo_z)/2,    r_mimo_x,r_mimo_y, r_mimo_z;
        m_mimo,  (rx/2+r_mimo_y/2)-rx/4, -ry/4, -(rz-r_mimo_z)/2,    r_mimo_y, r_mimo_x, r_mimo_z;
    ];
    configs(2).I_tensor = [
        0.04920693,  0.00009609,  0.00030431; 
        0.00009609,  0.04733911, -0.00013615; 
        0.00030431, -0.00013615,  0.01052161
    ]; % 計算モードでは空でOK
    
    % 構成3: 8U短辺とじMX
    configs(3).name = '8U短辺とじMX';
    configs(3).mode = 'compute';
    configs(3).parts = [
        M2/2,  0,    0,    0,    rx/2, ry, rz; 
        m_mimo,  0.0, (ry/2+r_mimo_y/2), (rz-r_mimo_z)/2,    r_mimo_x, r_mimo_y, r_mimo_z;
        m_mimo,  -(rx/2+r_mimo_y/2)+rx/4, -ry/4, (rz-r_mimo_z)/2,    r_mimo_y, r_mimo_x, r_mimo_z;
        m_mimo,  -(rx/2+r_mimo_y/2)+rx/4, ry/4, -(rz-r_mimo_z)/2,    r_mimo_y, r_mimo_x, r_mimo_z;
        m_mimo,  0.0, -(ry/2+r_mimo_y/2), -(rz-r_mimo_z)/2,    r_mimo_x, r_mimo_y, r_mimo_z
    ];
    configs(2).I_tensor = [
        0.04920693,  0.00009609,  0.00030431; 
        0.00009609,  0.04733911, -0.00013615; 
        0.00030431, -0.00013615,  0.01052161
    ]; % 計算モードでは空でOK

end