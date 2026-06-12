% compare_controllers_main.m
% 自动化对比倒立摆控制器性能（支持 LQR, Riccati, LMI, PD, PID）
% 可选是否使用 EBBO 优化控制器参数

clear; close all; clc;

% ======================= 系统参数 =======================
M = 1.0;    % 小车质量 (kg)
m = 0.1;    % 摆杆质量 (kg)
L = 0.5;    % 摆杆长度 (m)
g = 9.8;    % 重力加速度
% 获取线性化后的状态空间模型
[A, B, C, D] = pendulum_linear_model(M, m, L, g);

% ======================= 仿真参数 =======================
t_sim = 5;          % 仿真时间 (s)
dt = 0.01;          % 步长
x0 = [0.4; 0; 0.1; 0];  % 初始状态 [角度theta; 角速度dtheta; 位置x; 速度dx]

% ======================= 待测试的控制器 =======================
% 模式: 1=LQR, 2=Riccati, 3=LMI, 4=PD, 5=PID
% 每行 [mode, use_ebbo]，use_ebbo=0表示不使用EBBO优化，1表示使用
tests = [
    1, 0;   % LQR, 不用EBBO
    1, 1;   % LQR, 用EBBO
    2, 0;   % Riccati, 不用EBBO
    2, 1;   % Riccati, 用EBBO
    3, 0;   % LMI, 不用EBBO
    4, 0;   % PD, 不用EBBO
    4, 1;   % PD, 用EBBO
    5, 0;   % PID, 不用EBBO
    5, 1;   % PID, 用EBBO
];

% ======================= 结果存储 =======================
% 创建表格存储各次测试的性能指标
Results = table('Size', [0, 9], ...
    'VariableTypes', {'double', 'double', 'double', 'double', 'double', 'double', 'double', 'double', 'cell'}, ...
    'VariableNames', {'Mode', 'UseEBBO', 'ITAE_theta', 'ITAE_x', 'Overshoot_theta', 'Settling_theta', 'ControlEnergy', 'MaxPos', 'Info'});

% 保存每个测试的完整仿真数据，用于后续绘制对比图
ResultsData = struct('Mode', {}, 'UseEBBO', {}, 't', {}, 'x', {}, 'u', {}, 'info', {});

% ======================= 主循环 =======================
for i = 1:size(tests,1)
    mode = tests(i,1);
    use_ebbo = tests(i,2);
    
    fprintf('正在测试：模式 %d, EBBO=%d ...\n', mode, use_ebbo);
    
    % 1. 设计控制器（调用外部设计函数）
    try
        [K, K_PID, info] = controller_design(mode, A, B, use_ebbo);
    catch ME
        fprintf('  控制器设计失败：%s\n', ME.message);
        continue;
    end
    
    % 2. 仿真闭环系统（调用外部仿真函数）
    try
        [t, x, u, metrics] = simulate_closed_loop(A, B, mode, K, K_PID, x0, t_sim, dt);
    catch ME
        fprintf('  仿真失败：%s\n', ME.message);
        continue;
    end
    
    % 3. 记录性能指标到表
    row = table(mode, use_ebbo, ...
                metrics.itae_theta, metrics.itae_x, ...
                metrics.overshoot_theta, metrics.settling_theta, ...
                metrics.control_energy, metrics.max_pos, ...
                {info}, ...
                'VariableNames', {'Mode', 'UseEBBO', 'ITAE_theta', 'ITAE_x', ...
                                  'Overshoot_theta', 'Settling_theta', ...
                                  'ControlEnergy', 'MaxPos', 'Info'});
    Results = [Results; row];
    
    % 4. 保存仿真数据用于对比绘图
    idx = height(Results);
    ResultsData(idx).Mode = mode;
    ResultsData(idx).UseEBBO = use_ebbo;
    ResultsData(idx).t = t;
    ResultsData(idx).x = x;
    ResultsData(idx).u = u;
    ResultsData(idx).info = info;
end

% ======================= 保存性能指标表 =======================
disp('==================================================');
disp('对比结果汇总：');
disp(Results);
writetable(Results, 'controller_comparison_results.csv');
fprintf('性能指标已保存至 controller_comparison_results.csv\n');

% ======================= 绘制对比图 =======================
% 1. 性能指标条形图
plot_performance_bars(Results);

% 2. 分组时域响应对比图
if ~isempty(ResultsData)
    plot_grouped_comparisons(ResultsData);
end

% ======================= 辅助函数 =======================
function [A, B, C, D] = pendulum_linear_model(M, m, L, g)
    % 建立倒立摆线性化模型
    % 输入：
    %   M - 小车质量 (kg)
    %   m - 摆杆质量 (kg)
    %   L - 摆杆长度 (m)
    %   g - 重力加速度 (m/s^2)
    % 输出：
    %   A, B, C, D - 连续时间状态空间模型
    I = 1/12*m*L^2;      % 摆杆转动惯量
    l = 1/2*L;           % 摆杆质心到转轴距离
    % 中间系数计算
    t1 = m*(M+m)*g*l / ((M+m)*I + M*m*l^2);
    t2 = -m^2*g*l^2 / ((m+M)*I + M*m*l^2);
    t3 = -m*l / ((M+m)*I + M*m*l^2);
    t4 = (I + m*l^2) / ((M+m)*I + M*m*l^2);
    
    % 状态矩阵：x = [角度; 角速度; 位置; 速度]
    A = [0, 1, 0, 0;
         t1, 0, 0, 0;
         0, 0, 0, 1;
         t2, 0, 0, 0];
    B = [0; t3; 0; t4];
    C = eye(4);
    D = zeros(4,1);
end

function plot_performance_bars(Results)
    % 绘制性能指标条形图
    % 输入：
    %   Results - 包含各次测试性能指标的表
    modes = Results.Mode;
    ebbo = Results.UseEBBO;
    % 生成横轴标签：模式-优化标志
    labels = arrayfun(@(m,e) sprintf('%d-%d',m,e), modes, ebbo, 'UniformOutput',false);
    
    figure('Name','性能指标对比');
    subplot(2,2,1);
    bar(1:height(Results), Results.ITAE_theta);
    set(gca,'XTickLabel',labels); xtickangle(45);
    title('ITAE (角度)'); grid on;
    
    subplot(2,2,2);
    bar(1:height(Results), Results.Overshoot_theta);
    set(gca,'XTickLabel',labels); xtickangle(45);
    title('超调量 (%)'); grid on;
    
    subplot(2,2,3);
    bar(1:height(Results), Results.Settling_theta);
    set(gca,'XTickLabel',labels); xtickangle(45);
    title('调节时间 (s)'); grid on;
    
    subplot(2,2,4);
    bar(1:height(Results), Results.ControlEnergy);
    set(gca,'XTickLabel',labels); xtickangle(45);
    title('控制能量'); grid on;
    
    sgtitle('控制器性能指标对比');
    saveas(gcf, 'performance_bars.png');
end

function plot_grouped_comparisons(ResultsData)
    % 绘制分组对比图
    % 输入：
    %   ResultsData - 结构体数组，包含各次测试的完整时域数据
    % 1. use_ebbo=0 下所有控制器对比
    % 2. use_ebbo=1 下所有控制器对比
    % 3. 每个控制器有无 EBBO 对比（仅 LQR, Riccati, PD, PID）

    % 获取所有唯一的 mode 和 use_ebbo 组合
    modes = unique([ResultsData.Mode]);
    ebbo_vals = unique([ResultsData.UseEBBO]);

    % 颜色映射，每种模式一种颜色
    colors = lines(length(modes));

    % ------------------- 1. use_ebbo=0 对比 -------------------
    idx0 = [ResultsData.UseEBBO] == 0;
    if any(idx0)
        data0 = ResultsData(idx0);
        modes0 = [data0.Mode];
        % 按 mode 排序
        [~, sortIdx] = sort(modes0);
        data0 = data0(sortIdx);
        
        figure('Name','无EBBO优化控制器对比');
        % 角度
        subplot(2,2,1); hold on;
        for i = 1:length(data0)
            t = data0(i).t;
            theta = data0(i).x(:,1);
            plot(t, theta, 'Color', colors(i,:), 'LineWidth', 1.5, ...
                'DisplayName', sprintf('Mode %d', data0(i).Mode));
        end
        grid on; xlabel('时间 (s)'); ylabel('角度 (rad)'); title('角度响应 (无EBBO)');
        legend('Location','best');
        
        % 位置
        subplot(2,2,2); hold on;
        for i = 1:length(data0)
            t = data0(i).t;
            pos = data0(i).x(:,3);
            plot(t, pos, 'Color', colors(i,:), 'LineWidth', 1.5, ...
                'DisplayName', sprintf('Mode %d', data0(i).Mode));
        end
        grid on; xlabel('时间 (s)'); ylabel('位置 (m)'); title('小车位置 (无EBBO)');
        legend('Location','best');
        
        % 控制输入
        subplot(2,2,3); hold on;
        for i = 1:length(data0)
            t = data0(i).t;
            u = data0(i).u;
            plot(t, u, 'Color', colors(i,:), 'LineWidth', 1.5, ...
                'DisplayName', sprintf('Mode %d', data0(i).Mode));
        end
        grid on; xlabel('时间 (s)'); ylabel('控制输入'); title('控制输入 (无EBBO)');
        legend('Location','best');
        
        sgtitle('无 EBBO 优化时各控制器对比');
        saveas(gcf, 'compare_no_ebbo.png');
    end

    % ------------------- 2. use_ebbo=1 对比 -------------------
    idx1 = [ResultsData.UseEBBO] == 1;
    if any(idx1)
        data1 = ResultsData(idx1);
        modes1 = [data1.Mode];
        [~, sortIdx] = sort(modes1);
        data1 = data1(sortIdx);
        
        figure('Name','有EBBO优化控制器对比');
        % 角度
        subplot(2,2,1); hold on;
        for i = 1:length(data1)
            t = data1(i).t;
            theta = data1(i).x(:,1);
            plot(t, theta, 'Color', colors(i,:), 'LineWidth', 1.5, ...
                'DisplayName', sprintf('Mode %d', data1(i).Mode));
        end
        grid on; xlabel('时间 (s)'); ylabel('角度 (rad)'); title('角度响应 (有EBBO)');
        legend('Location','best');
        
        % 位置
        subplot(2,2,2); hold on;
        for i = 1:length(data1)
            t = data1(i).t;
            pos = data1(i).x(:,3);
            plot(t, pos, 'Color', colors(i,:), 'LineWidth', 1.5, ...
                'DisplayName', sprintf('Mode %d', data1(i).Mode));
        end
        grid on; xlabel('时间 (s)'); ylabel('位置 (m)'); title('小车位置 (有EBBO)');
        legend('Location','best');
        
        % 控制输入
        subplot(2,2,3); hold on;
        for i = 1:length(data1)
            t = data1(i).t;
            u = data1(i).u;
            plot(t, u, 'Color', colors(i,:), 'LineWidth', 1.5, ...
                'DisplayName', sprintf('Mode %d', data1(i).Mode));
        end
        grid on; xlabel('时间 (s)'); ylabel('控制输入'); title('控制输入 (有EBBO)');
        legend('Location','best');
        
        sgtitle('有 EBBO 优化时各控制器对比');
        saveas(gcf, 'compare_with_ebbo.png');
    end

    % ------------------- 3. 每个控制器有无 EBBO 对比 -------------------
    % 针对 LQR (mode 1), Riccati (2), PD (4), PID (5)
    target_modes = [1, 2, 4, 5];
    for m = target_modes
        % 获取该 mode 下有无 EBBO 的数据
        idx_mode = [ResultsData.Mode] == m;
        data_mode = ResultsData(idx_mode);
        if length(data_mode) == 2  % 应该有 use_ebbo=0 和 1 两个数据
            % 排序，确保无 EBBO 在前
            [~, sortIdx] = sort([data_mode.UseEBBO]);
            data_mode = data_mode(sortIdx);
            label0 = sprintf('Mode %d, no EBBO', m);
            label1 = sprintf('Mode %d, with EBBO', m);
            
            figure('Name', sprintf('Mode %d 有无EBBO对比', m));
            % 角度
            subplot(2,2,1); hold on;
            plot(data_mode(1).t, data_mode(1).x(:,1), 'b-', 'LineWidth', 1.5, 'DisplayName', label0);
            plot(data_mode(2).t, data_mode(2).x(:,1), 'r-', 'LineWidth', 1.5, 'DisplayName', label1);
            grid on; xlabel('时间 (s)'); ylabel('角度 (rad)'); title('角度响应对比');
            legend('Location','best');
            
            % 位置
            subplot(2,2,2); hold on;
            plot(data_mode(1).t, data_mode(1).x(:,3), 'b-', 'LineWidth', 1.5, 'DisplayName', label0);
            plot(data_mode(2).t, data_mode(2).x(:,3), 'r-', 'LineWidth', 1.5, 'DisplayName', label1);
            grid on; xlabel('时间 (s)'); ylabel('位置 (m)'); title('小车位置对比');
            legend('Location','best');
            
            % 控制输入
            subplot(2,2,3); hold on;
            plot(data_mode(1).t, data_mode(1).u, 'b-', 'LineWidth', 1.5, 'DisplayName', label0);
            plot(data_mode(2).t, data_mode(2).u, 'r-', 'LineWidth', 1.5, 'DisplayName', label1);
            grid on; xlabel('时间 (s)'); ylabel('控制输入'); title('控制输入对比');
            legend('Location','best');
            
            sgtitle(sprintf('控制器模式 %d 有无 EBBO 优化对比', m));
            saveas(gcf, sprintf('mode%d_ebbo_compare.png', m));
        end
    end
end