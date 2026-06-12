function [best_fitness, best_solution, Convergence_curve] = EBBO(N, Max_iteration, lb, ub, dim, fobj)
    % Check and expand boundaries if they are scalars
    if max(size(lb) == 1)
        lb = lb .* ones(1, dim);
        ub = ub .* ones(1, dim);
    end 
    
    % Initialize population
    population = lb + (ub - lb) .* rand(N, dim);
    fitness = zeros(N, 1);
    
    % 初始化最佳解
    BestF = inf;
    BestX = [];
    
    for i = 1:N
        fitness(i) = fobj(population(i, :));
        if fitness(i) < BestF
            BestF = fitness(i);
            BestX = population(i, :);
        end
    end
    
    best_fitness = BestF;
    best_solution = BestX;
    
    % Convergence curve
    Convergence_curve = zeros(1, Max_iteration);
    Convergence_curve(1) = best_fitness;
    
    % Main loop
    for t = 2:Max_iteration
        % Exploration-exploitation factor
        E = sin(pi/2 * t / Max_iteration);
        
        %% ==================== 第一阶段：BBO核心更新 ====================
        for i = 1:N
            % 保存当前位置用于比较
            current_position = population(i, :);
            current_fitness = fitness(i);
            
            if rand < E  % Exploitation phase - 信息交换
                % 从其他个体和最佳经验中学习
                for j = 1:dim
                    k = randi([1, N]);
                    while k == i  % 确保不选择自身
                        k = randi([1, N]);
                    end
                    % 学习公式
                    population(i, j) = population(i, j) + rand * (population(k, j) - population(i, j)) + rand * (best_solution(j) - population(i, j));
                end
            else  % Exploration phase - 动态角色分工
                % 动态角色分工
                [~, sorted_idx] = sort(fitness);
                architects_idx = sorted_idx(1:round(N * 0.25));
                
                if ismember(i, architects_idx)  % 如果是架构师
                    % 从其他架构师学习
                    for j = 1:dim
                        if rand < 0.5
                            k = architects_idx(randi(length(architects_idx)));
                            population(i, j) = population(i, j) + rand * (population(k, j) - population(i, j));
                        end
                    end
                else  % 如果是探索者
                    % 从架构师学习和探索
                    for j = 1:dim
                        if rand < 0.5
                            k = architects_idx(randi(length(architects_idx)));
                            population(i, j) = population(i, j) + rand * (population(k, j) - population(i, j));
                        else
                            % 定义随迭代次数减小的扰动因子
                            disturbance = cos(pi/2 * t / Max_iteration) * (ub(j) - lb(j)) * randn / 10;
                            % 对当前位置进行小扰动
                            population(i, j) = population(i, j) + disturbance;
                        end
                    end
                end
            end
            
            % 边界检查
            population(i, :) = max(population(i, :), lb);
            population(i, :) = min(population(i, :), ub);
            
            % 更新适应度（贪婪选择）
            new_fitness = fobj(population(i, :));
            if new_fitness >= current_fitness
                % 如果新解不如原解，有一定概率保留原解
                if rand > 0.3
                    population(i, :) = current_position;
                    new_fitness = current_fitness;
                end
            end
            
            fitness(i) = new_fitness;
            
            % 更新全局最优
            if new_fitness < best_fitness
                best_fitness = new_fitness;
                best_solution = population(i, :);
            end
        end
        
        %% ==================== 第二阶段：变异增强 ====================
        mutation_rate = 0.3 * (1 - t/Max_iteration);  % 变异率随迭代递减
        
        for i = 1:N
            % 以一定概率进行变异
            if rand < mutation_rate
                p = 0.5; % 选择概率
                F = rand; % 缩放因子
                
                % 变异操作
                if rand > p
                    % 从种群中随机选择4个不同的个体
                    r1 = randi([1, N]);
                    r2 = randi([1, N]);
                    r3 = randi([1, N]);
                    r4 = randi([1, N]);
                    
                    % 确保选择的个体互不相同
                    while r1 == i
                        r1 = randi([1, N]);
                    end
                    while r2 == i || r2 == r1
                        r2 = randi([1, N]);
                    end
                    while r3 == i || r3 == r1 || r3 == r2
                        r3 = randi([1, N]);
                    end
                    while r4 == i || r4 == r1 || r4 == r2 || r4 == r3
                        r4 = randi([1, N]);
                    end
                    
                    mutated_solution = best_solution + F * (population(r1, :) - population(r2, :)) + F * (population(r3, :) - population(r4, :));
                else
                    mutated_solution = population(i, :);
                end
                
                % 边界检查
                Flag4ub = mutated_solution > ub;
                Flag4lb = mutated_solution < lb;
                mutated_solution = (mutated_solution .* (~(Flag4ub + Flag4lb))) + ub .* Flag4ub + lb .* Flag4lb;
                % ======================
                
                % 评估变异解
                mutated_fitness = fobj(mutated_solution);
                
                % 贪婪选择：只保留更好的解
                if mutated_fitness < fitness(i)
                    population(i, :) = mutated_solution;
                    fitness(i) = mutated_fitness;
                    
                    % 更新全局最优
                    if mutated_fitness < best_fitness
                        best_fitness = mutated_fitness;
                        best_solution = mutated_solution;
                    end
                end
            end
        end
        
        %% ==================== 第三阶段：对立学习 ====================
        if mod(t, 2) == 0  % 每隔一次迭代进行对立学习
            % 计算中间点
            M = (lb + ub) / 2;
            swarm_opti = zeros(N, dim);
            
            % 生成对立解
            for i = 1:N
                if norm(population(i, :)) < norm(M)
                    swarm_opti(i, :) = M + rand^2 * sin(2 * pi * rand) * population(i, :) / 2;
                else
                    swarm_opti(i, :) = M - rand^2 * sin(2 * pi * rand) * population(i, :) / 2;
                end
            end
            
            % 边界控制
            Flag4ub = swarm_opti > ub;
            Flag4lb = swarm_opti < lb;
            swarm_opti = (swarm_opti .* (~(Flag4ub + Flag4lb))) + ub .* Flag4ub + lb .* Flag4lb;
            
            % 更新种群
            for i = 1:N
                op_fitness = fobj(swarm_opti(i, :)); % 对立解的函数值
                
                % 更新全局最优
                if op_fitness < best_fitness
                    best_fitness = op_fitness;
                    best_solution = swarm_opti(i, :);
                end
                
                % 贪婪选择：保留更好的解
                if op_fitness < fitness(i)
                    population(i, :) = swarm_opti(i, :);
                    fitness(i) = op_fitness;
                end
            end
            % ==========================
        end
        
        %% ==================== 精英保留策略 ====================
        % 找到当前最优解
        [current_best_fitness, best_idx] = min(fitness);
        if current_best_fitness < best_fitness
            best_fitness = current_best_fitness;
            best_solution = population(best_idx, :);
        end
        
        % 用最佳解替换最差解（有一定概率）
        if rand > 0.7
            [~, worst_idx] = max(fitness);
            population(worst_idx, :) = best_solution;
            fitness(worst_idx) = best_fitness;
        end
        
        % 更新收敛曲线
        Convergence_curve(t) = best_fitness;
    end
end