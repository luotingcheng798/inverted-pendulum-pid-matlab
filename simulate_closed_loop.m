function [t, x, u, metrics] = simulate_closed_loop(A, B, mode, K, K_PID, x0, T, dt)
% 仿真闭环系统（线性化模型），计算性能指标
% 输入：
%   A,B     - 系统矩阵
%   mode    - 控制器模式: 1=LQR, 2=Riccati, 3=LMI, 4=PD, 5=PID
%   K       - PD 部分增益（4维）
%   K_PID   - 完整 PID 增益（6维，仅 mode=5 时有效）
%   x0      - 初始状态 (4维)
%   T, dt   - 仿真时长和步长
% 输出：
%   t       - 时间向量
%   x       - 状态轨迹 (Nx4)，状态顺序 [theta; dtheta; x; dx]
%   u       - 控制输入轨迹 (Nx1)
%   metrics - 结构体，包含各项性能指标：
%             .itae_theta       - 角度的ITAE指标
%             .itae_x           - 位置的ITAE指标
%             .overshoot_theta  - 角度超调量 (%)
%             .settling_theta   - 角度调节时间 (s)
%             .control_energy   - 控制能量 (积分u^2)
%             .max_pos          - 小车最大绝对位置 (m)

    t = (0:dt:T)';                 % 时间向量，列向量
    N = length(t);
    U = zeros(N,1);                % 无外部扰动输入
    
    if mode == 5  % PID: 增广系统
        % 构建增广状态矩阵 [theta; dtheta; x; dx; int_theta; int_x]
        Aa = zeros(6,6);
        Aa(1:4, 1:4) = A;         % 原系统部分
        Aa(5,1) = 1;               % int_theta 导数 = theta
        Aa(6,3) = 1;               % int_x 导数 = x
        Ba = [B; 0; 0];            % 增广输入矩阵
        Ka = K_PID;                % PID增益 [Kp_th, Kd_th, Kp_x, Kd_x, Ki_th, Ki_x]
        At = Aa - Ba*Ka;           % 闭环系统矩阵
        Ct = eye(6);               % 全状态输出
        Dt = zeros(6,1);           % 无直接馈通
        x0_aug = [x0; 0; 0];       % 增广初始状态，积分初始值为0
        odraw = lsim(At, Ba, Ct, Dt, U, t, x0_aug);
        x = odraw(:,1:4);          % 提取前4个状态（原系统状态）
        u = -Ka * odraw';          % 控制量 = -Ka * x_aug
        u = u(:);                  % 转换为列向量
    else
        % 普通状态反馈控制器（LQR, Riccati, LMI, PD）
        At = A - B*K;              % 闭环系统矩阵
        Ct = eye(4);               % 全状态输出
        Dt = zeros(4,1);
        odraw = lsim(At, B, Ct, Dt, U, t, x0);
        x = odraw;
        u = -K * x';               % 控制量 = -K * x
        u = u(:);
    end
    
    % 提取状态变量
    theta = x(:,1);
    pos   = x(:,3);
    
    % ===================== 计算性能指标 =====================
    % ITAE (时间乘以绝对误差积分)
    itae_theta = trapz(t, t.*abs(theta));
    itae_x     = trapz(t, t.*abs(pos));
    
    % 角度超调量 (相对于初始值的百分比)
    overshoot_theta = (max(theta) - theta(1)) / abs(theta(1)) * 100;
    
    % 角度调节时间 (进入稳态 ±2% 并保持)
    steady_thresh = 0.02 * abs(theta(1));    % 稳态误差带
    % 从最后往前找第一个超过稳态带的点
    idx = find(abs(theta - theta(end)) > steady_thresh, 1, 'last');
    if isempty(idx)
        settling_theta = 0;                  % 整个过程中始终在带内
    else
        settling_theta = t(idx);
    end
    
    % 控制能量 (控制输入的平方积分)
    control_energy = trapz(t, u.^2);
    
    % 小车最大绝对位置
    max_pos = max(abs(pos));
    
    % 打包输出
    metrics = struct();
    metrics.itae_theta = itae_theta;
    metrics.itae_x = itae_x;
    metrics.overshoot_theta = overshoot_theta;
    metrics.settling_theta = settling_theta;
    metrics.control_energy = control_energy;
    metrics.max_pos = max_pos;
end