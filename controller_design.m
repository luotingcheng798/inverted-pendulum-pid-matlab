function [K, K_PID, info] = controller_design(mode, A, B, use_ebbo)
% 设计倒立摆控制器
% 输入：
%   mode   - 控制器类型: 1=LQR, 2=Riccati, 3=LMI, 4=PD, 5=PID
%   A,B    - 状态矩阵
%   use_ebbo - 是否使用 EBBO 优化（仅对 LQR, Riccati, PD, PID 有效）
% 输出：
%   K      - 反馈增益矩阵（行向量，4列）
%   K_PID  - PID 控制器完整增益（6列，仅模式5时有效）
%   info   - 附加信息字符串

    info = '';
    
    switch mode
        case {1, 2}  % LQR / Riccati
            if use_ebbo
                % 使用 EBBO 优化 Q 和 R
                dim = 5;  % [q1,q2,q3,q4,R]
                lb = [1, 1, 1, 1, 0.1];
                ub = [500, 50, 500, 50, 10];
                fobj = @(vars) cost_eval_controller(vars, A, B, mode);
                [~, best_sol, ~] = EBBO(20, 30, lb, ub, dim, fobj);
                Q = diag(best_sol(1:4));
                R = best_sol(5);
                info = sprintf('EBBO优化 Q=[%.2f,%.2f,%.2f,%.2f], R=%.2f', best_sol(1:4), best_sol(5));
            else
                % 默认权重
                Q = diag([100, 1, 100, 1]);
                R = 1;
                info = '默认权重 Q=diag([100,1,100,1]), R=1';
            end
            
            if mode == 1
                [K, ~, ~] = lqr(A, B, Q, R);
                info = ['LQR, ' info];
            else % Riccati
                X = care(A, B, Q, R);
                K = inv(R) * B' * X;
                info = ['Riccati, ' info];
            end
            K_PID = [];
            
        case 3  % LMI
            % 需要 YALMIP
            if ~exist('sdpvar','file')
                error('YALMIP 未安装，无法使用 LMI 控制器');
            end
            % 直接调用 calculate_LMI 子函数
            K = calculate_LMI(A, B);
            K_PID = [];
            info = 'LMI 状态反馈';
            
        case 4  % PD
            if use_ebbo
                dim = 4;
                % 搜索范围（负增益）
                lb = [-300, -100, -100, -100];
                ub = [-10, -1, -1, -1];
                fobj = @(vars) cost_eval_controller(vars, A, B, 4);
                [~, K, ~] = EBBO(20, 30, lb, ub, dim, fobj);
                info = sprintf('EBBO优化 PD 增益: [%.2f, %.2f, %.2f, %.2f]', K);
            else
                % 默认 PD 增益（经验值）
                K = [-130, -32, -30, -25];
                info = '默认 PD 增益';
            end
            K_PID = [];
            
        case 5  % PID
            if use_ebbo
                dim = 6;
                % 搜索范围（负增益）
                lb = [-300, -100, -100, -100, -20, -10];
                ub = [-10, -1, -1, -1, -0.01, -0.01];
                fobj = @(vars) cost_eval_controller(vars, A, B, 5);
                [~, best_sol, ~] = EBBO(30, 40, lb, ub, dim, fobj);
                K_PID = best_sol;
                K = K_PID(1:4);
                info = sprintf('EBBO优化 PID 增益: [%.2f, %.2f, %.2f, %.2f, %.2f, %.2f]', K_PID);
            else
                % 默认 PID 增益
                K_PID = [-130, -32, -30, -25, -2, -0.5];
                K = K_PID(1:4);
                info = '默认 PID 增益';
            end
            
        otherwise
            error('未知控制器模式');
    end
    
    % 确保 K 是行向量
    K = K(:)';
end

function K = calculate_LMI(A, B)
    % 使用 YALMIP 求解 LMI 反馈增益
    % 输入：
    %   A, B - 系统矩阵
    % 输出：
    %   K    - 状态反馈增益矩阵（行向量）
    F = sdpvar(1, 4);
    P = sdpvar(4, 4);
    epsilon = 1e-6;
    LMI = [P >= epsilon*eye(4)];
    LMI = [LMI, A*P + P*A' + B*F + F'*B' <= -epsilon*eye(4)];
    options = sdpsettings('verbose', 0, 'solver', 'lmilab');
    sol = solvesdp(LMI, [], options);
    if sol.problem ~= 0
        error('LMI 求解失败');
    end
    K = -double(F) * inv(double(P));
end