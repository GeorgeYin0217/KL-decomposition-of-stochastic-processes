function X_t_samples = MSRM_nonstationary_compare(num_samples)
% --- 物理参数 ---
z = [35,40,45,50];       % 测量点高度
n_4 = length(z);         % 过程维度


% --- 模拟参数 ---
N_4 = 300;              % 每个过程的谐波数
T_total = 600;          % 总模拟时间 [s]
fs = 2;                 % 采样频率
dt = 1/fs;              % 时间步长
t = 0:dt:T_total-dt;    % 时间向量
num_t = length(t);      % 时间点数

fs_1 = 0.5*fs;                      % SRM计算频率(等于0.5*fs)
f_k = linspace(0,fs_1,num_t);       % SRM频率向量
freq_x = linspace(0,fs_1,N_4+1);    % SRM分段
dfreq_x = abs(freq_x(1)-freq_x(2)); % SRM频率间隔
domega_x = 2*pi*dfreq_x;            % SRM频率间隔(rad/s)
% --- 频率参数 ---
f_max = fs / 2;         % 最大频率
df = f_max / num_t;     % 频率分辨率
delta_omega = 2*pi*df;
%% ------------------------------------------------------------------------
%                      模拟主程序
% -------------------------------------------------------------------------

% --- 预分配内存---
X_t_samples = zeros(n_4, num_samples, num_t); % 存储所有样本

% --- 外层循环: 生成 num_samples 个样本 ---
for sampleIdx = 1 : num_samples
    % 为当前样本生成随机频率和相位 
    omega_ml = zeros(n_4, N_4); % omega_ml(m, l)
    for m = 1:n_4
        for l = 1:N_4
            omega_ml(m, l) = max(0, (l - 1) * domega_x + m * domega_x / n_4);
        end
    end
    phi_ml = 2 * pi * rand(n_4, N_4);

    % --- 计算当前样本的时程 xk(t) ---
    xk = zeros(n_4, num_t);

    % 使用 parfor 加速 j 循环 
    for j = 1 : n_4 % 循环输出过程维度 
        xk_j = zeros(1, num_t); % 当前过程 j 的时程
        for m = 1 : n_4 % 循环输入过程维度
            for l = 1 : N_4 % 循环谐波
                freq = omega_ml(m, l); % 当前频率 omega_ml

                % --- 核心步骤: 计算时变 H_jm(omega_ml, t) ---
                % H_jm(omega, t) 是 S(omega, t) Cholesky分解的 (j, m) 元素
                % 我们需要对每个时间点 t 计算 S(freq, t) 并分解

                % 定义一个函数句柄，用于计算特定 freq 和 下，随时间变化的 H 值
                % 这个函数句柄将作为 arrayfun 的输入
                H_jm_at_freq_func = @(t_val) calculate_Hjm_element(freq, t_val, j, m, assemble_S_matrix_func);
                % 使用 arrayfun 高效计算 H_jm 在所有时间点的值
                % H_value_t 是一个向量，长度为 num_t
                H_value_t = arrayfun(H_jm_at_freq_func, t);
                % --- 计算时变幅值和相位 ---
                % 幅值 A_jml(t) = 2 * |H_jm(omega_ml, t)| * sqrt(Δω)
                % 因为 S 是实对称矩阵，H 也是实数矩阵
                amplitude_t = 2 * abs(H_value_t) * sqrt(domega_x);
                % 相位 θ_jml(t) = angle(H_jm(omega_ml, t))
                % 因为 H 是实数, angle(H) 为 0 或 pi
                theta_t = angle(H_value_t);
                % 总相位
                phase_term = freq * t - theta_t + phi_ml(m, l);
                % --- 叠加到 xk_j(t) ---
                xk_j = xk_j + amplitude_t .* cos(phase_term);

            end % end l
        end % end m
        xk(j, :) = xk_j; % 存储计算好的过程 j 的时程
    end % end j

    % --- 存储当前样本 ---
    X_t_samples(:, sampleIdx, :) = xk;

end % end sampleIdx


end