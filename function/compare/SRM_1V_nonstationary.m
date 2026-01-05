function X_t_samples = SRM_1V_nonstationary(num, f_s,num_samples)
% 参数设置和预定义
t_max = num / f_s;
t = linspace(0, t_max, num);
num_x = num;  % WAFO 方法中，谐波叠加数等于时间点数
omega_min_k = -pi * f_s; % WAFO 方法的频率范围
omega_max_k = pi * f_s;
omega_k = linspace(omega_min_k, omega_max_k, num_x);
delta_omega = omega_k(2) - omega_k(1);
% 获取功率谱密度和调制函数
[S_omega, a_non, ~] = getPSD_1D(2);
% 将符号函数转为离散值 (向量化)
syms omega;
S_omega_k = double(subs(S_omega, omega, omega_k));
% 计算标准差向量 (向量化)
sigma_k = sqrt(2 * S_omega_k * delta_omega);
% 初始化输出矩阵
X_t_samples = zeros(num_samples, num);
% 生成样本 (向量化和矩阵运算)
for n = 1:num_samples
    phi_k = 2 * pi * rand(1, num_x);
    A_k = sigma_k;
    omega_t = omega_k.' * t;
    phi_matrix = phi_k.' * ones(1, num);
    X_t = sum(A_k.' .* cos(omega_t + phi_matrix), 1);
    X_t_samples(n, :) = X_t;
end
% 非平稳调制 (向量化)
syms t_a;
a_non_t = double(subs(a_non, t_a, t));
X_t_samples = a_non_t .* X_t_samples;
end