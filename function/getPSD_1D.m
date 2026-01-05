function [S_omega, a_non, S_freq] = getPSD_1D(example_num)
    % getSpectrumExample - 根据输入示例编号返回功率谱密度函数S_omega、调制函数a_non（如果存在）和频率域功率谱密度S_freq。
    % 
    % 输入参数：
    %   example_num - 示例编号 (0, 1, 2, 3, 4, 5)
    % 
    % 输出参数：
    %   S_omega - 符号化的功率谱密度函数
    %   a_non - 符号化的调制函数（如果不存在，返回[]）
    %   S_freq - 转换为频率的功率谱密度函数
    %
    syms omega tau t_a f
    
    % 初始化输出
    S_omega = [];
    a_non = [];
    S_freq = [];
    
    switch example_num
        case 0
            % 示例0: 平稳过程功率谱密度函数 (PSD)
            S_omega = (2.3562e9) / (pi * (9.4248^2 + omega^2));
            a_non = 4 * (exp(-0.1 * t_a) - exp(-0.2 * t_a)); % 调制函数

        case 1
            % 示例1: Kanai-Tajimi谱
            xi_g = 0.4;           % 地基阻尼比
            omega_g = 5.0;        % 地基固有频率 (rad/s)
            S0 = 0.05;            % 平稳过程功率谱密度 (m^2/s^3)
            S_omega = ((1+4 * xi_g * omega_g^3) * S0) / ...
                      ((omega_g^2 - omega^2)^2 + 4 * xi_g^2 * omega_g^2 * omega^2);
            t1=8;
            t2=20;
            a=0.1572;
            a_non = piecewise(...
                0 <= t_a & t_a <= t1, (t_a/t1)^2,...
                t1 <= t_a & t_a <= t2, 1,...
                t2 <= t_a, exp(-a*(t_a-t2)),...
                0);


        case 2
            % 示例2: Clough-Penzien谱
            omega_g = 22.964;
            omega_f = 0.18;
            xi_g = 0.746;
            xi_f = 1.108;
            S0 = 9.208e-4;
            S_omega = S0 * (1 + 4*xi_g^2 * (omega/omega_g)^2) / ((omega^2 - omega_g^2)^2 + 4*xi_g^2 * omega^2 * omega_g^2) ...
              * (omega^4) / ((omega^2 - omega_f^2)^2 + 4*xi_f^2 * omega^2 * omega_f^2);

            t1 = 0.8;
            t2 = 7;
            c = 0.35;
            a_non = piecewise(...
                0 <= t_a & t_a < t1, (t_a / t1)^2,...
                t1 <= t_a & t_a < t2, 1,...
                t_a >= t2, exp(-c * (t_a - t2)),...
                0);

        case 3
            % 示例3: 风速谱
            k_0 = 0.0033;
            c_1 = 600;
            V_10 = 10;
            A = 6 * k_0 * V_10^2;
            alpha = 3.6239 * V_10 / c_1;
            beta = 2.6853 * V_10 / c_1 * 1j;
            S_omega = (A / pi) * (2 * alpha * omega^2) / ...
                      (pi * omega^4 + 2 * (alpha^2 - beta^2) * omega^2 + (alpha^2 + beta^2)^2);

        case 4
            % 示例4: 地震谱 (D-C模型)
            phi_g = 0.64;         % 地基阻尼比
            omega_g = 25.13;      % 地基固有频率 (rad/s)
            S_0 = 1;              % 平稳过程功率谱密度 (m^2/s^3)
            D = 1/(28*pi);
            omega_0 = 1.83;
            S_omega = ((omega_g^4 + 4 * phi_g^2 * omega_g^2 * omega^2) / ...
                       ((omega^2 - omega_g^2)^2 + 4 * phi_g^2 * omega_g^2 * omega^2)) * ...
                      (1 / (1 + (D * omega)^2)) * ...
                      (1 / ((omega^2 + omega_0^2)^2)) * S_0;

        case 5
            % 示例5: Clough-Penzien谱
            omega_g = 18.21;
            varsigma_g = 0.72;
            S_0 = 2.17e-3;
            omega_f = 0.1 * omega_g;
            varsigma_f = varsigma_g;
            S_omega = ((omega_g^4 + 4 * varsigma_g^2 * omega_g^2 * omega^2) / ...
                       ((omega_g^2 - omega^2)^2 + 4 * varsigma_g^2 * omega_g^2 * omega^2)) * ...
                      ((omega^4) / ...
                       ((omega_f^2 - omega^2)^2 + 4 * varsigma_f^2 * omega_f^2 * omega^2)) * S_0;

        otherwise
            error('Invalid example number. Please input a number between 0 and 5.');
    end

    % 转换为Hz域 (S_freq)
    S_freq = 2 * pi * subs(S_omega, omega, 2 * pi * f); % 由PSD转化而来的Hz需要满足物理关系
end