function J = cost_eval_controller(vars, A, B, mode)
% 用于 EBBO 优化的代价函数
% 与 dlb.m 中的 cost_eval 逻辑相同，但独立出来以便调用
% 输入：
%   vars - 待优化的参数向量（维度取决于mode）
%   A,B  - 系统状态矩阵
%   mode - 控制器类型: 1=LQR权重优化, 2=Riccati权重优化, 4=PD增益优化, 5=PID增益优化
% 输出：
%   J    - ITAE性能指标（越小越好），若系统不稳定则返回很大的惩罚值

    if mode == 1 % LQR
        Q = diag(vars(1:4));
        R = vars(5);
        [K, ~, ~] = lqr(A, B, Q, R);
        At = A - B*K;
    elseif mode == 2 % Riccati
        Q = diag(vars(1:4));
        R = vars(5);
        X = care(A, B, Q, R);
        K = inv(R) * B' * X;
        At = A - B*K;
    elseif mode == 4 % PD
        K = vars; % [Kp_th, Kd_th, Kp_x, Kd_x]
        At = A - B*K;
    elseif mode == 5 % PID
        Aa = zeros(6,6);
        Aa(1:4,1:4) = A;
        Aa(5,1) = 1;
        Aa(6,3) = 1;
        Ba = [B; 0; 0];
        Ka = vars;
        At = Aa - Ba*Ka;
    else
        error('不支持的模式');
    end
    
    % 稳定性检查：若闭环系统存在非负实部极点，则给予极大惩罚
    if max(real(eig(At))) >= 0
        J = 1e6 + 1e4 * max(real(eig(At)));
        return;
    end
    
    % 仿真初始条件响应
    t = 0:0.02:3;                              % 仿真时间向量（3秒，步长0.02s）
    sys = ss(At, zeros(size(At,1),1), eye(size(At,1)), zeros(size(At,1),1));
    if mode == 5
        x0 = [0.2; 0; 0; 0; 0; 0];            % 增广系统初始状态 [theta; dtheta; x; dx; int_theta; int_x]
    else
        x0 = [0.2; 0; 0; 0];                  % 常规系统初始状态 [theta; dtheta; x; dx]
    end
    [~, t_sim, x] = initial(sys, x0, t);
    % 检查仿真结果是否有效
    if isempty(x) || any(isnan(x(:))) || any(isinf(x(:)))
        J = 1e6;
        return;
    end
    
    % 计算 ITAE 指标（时间乘以绝对误差积分）
    error_theta = abs(x(:,1));                 % 角度误差
    error_pos   = abs(x(:,3));                 % 位置误差（权重0.1）
    J = sum(t_sim .* (error_theta + 0.1*error_pos)) * (t(2)-t(1));
end