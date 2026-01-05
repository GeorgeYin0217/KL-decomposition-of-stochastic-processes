function [avg_cpsd, rel_err] = plot_crossPSD(S_freq, X_t_samples1, X_t_samples2, f_s, window_length, noverlap, nfft, varargin)
% plot_crossPSD - 绘制 Welch 估计的集合平均互功率谱 (CPSD) 与理论互功率谱，并返回相对误差
%
% 说明：
%   - Welch 方法返回的是 Hz 下的单边谱；输入的理论谱 S_freq 应为双边谱，
%     因此在函数内乘以 2 做一致性（常见工程约定）。
%
% 输入参数：
%   S_freq        - 理论互功率谱的符号函数（自变量为 f，双边谱）
%   X_t_samples1  - 样本矩阵1，大小：m × n（m 组样本，n 点）
%   X_t_samples2  - 样本矩阵2，大小：m × n（与上同 m）
%   f_s           - 采样频率 (Hz)
%   window_length - 窗函数长度（2 的幂次较佳；越小越平滑，越大频率分辨率更高）
%   noverlap      - 重叠样本数（通常取 window_length/2）
%   nfft          - FFT 点数（通常等于信号长度）
%   varargin      - 可选：自定义窗函数向量（默认使用 Hamming 窗）
%
% 输出：
%   avg_cpsd      - 集合平均 Welch CPSD（单边，复值，长度 nfft/2+1）
%   rel_err       - 与理论 CPSD（单边）在幅值上的相对 L2 误差（标量）
%
% 误差定义（幅值域 L2 相对误差）：
%   rel_err = || |avg_cpsd| - |theoretical_CPSD| ||_2  /  max( || |theoretical_CPSD| ||_2 , eps )

    % ---------------- 窗函数处理 ----------------
    if isempty(varargin)
        window = hamming(window_length);     % 默认 Hamming 窗
    else
        window = varargin{1};                % 用户自定义窗向量
    end

    % ---------------- 维度检查 ----------------
    [num_signals1, n1] = size(X_t_samples1);
    [num_signals2, n2] = size(X_t_samples2);
    if num_signals1 ~= num_signals2
        error('两个样本矩阵的信号数量（行数）必须相等！');
    end
    if n1 ~= n2
        error('两个样本矩阵每条信号的长度（列数）必须相等！');
    end

    % ---------------- 逐对计算 CPSD 并集合平均 ----------------
    all_cpsd = zeros(nfft/2 + 1, num_signals1);  % 单边谱长度
    for i = 1:num_signals1
        % cpsd 返回单边谱 Pxy(f) 与频率轴 f_vec（长度 nfft/2+1）
        [Pxy, f_vec] = cpsd(X_t_samples1(i, :)', X_t_samples2(i, :)', window, noverlap, nfft, f_s);
        all_cpsd(:, i) = Pxy;
    end
    avg_cpsd = mean(all_cpsd, 2);                % 集合平均（复值）

    % ---------------- 理论 CPSD（与 Welch 单边对应） ----------------
    % 输入的 S_freq 是双边谱（Hz），故乘以 2 与 Welch 单边对应
    syms f
    theoretical_CPSD = 2 * double(subs(S_freq, f, f_vec));   % 复值/实值皆可，长度匹配 f_vec

    % ---------------- 计算相对误差（幅值域 L2） ----------------
    % 数值健壮性处理：去掉 NaN/Inf
    mag_est = abs(avg_cpsd);
    mag_th  = abs(theoretical_CPSD);
    mag_est(~isfinite(mag_est)) = 0;
    mag_th(~isfinite(mag_th))   = 0;

    denom = norm(mag_th, 2);
    if denom < eps
        % 若理论谱全零（或接近零），则以估计谱的范数做归一，避免除零
        denom = max(norm(mag_est, 2), eps);
    end
    rel_err = norm(mag_est - mag_th, 2) / denom;

    % ---------------- 绘图（英文标签，符合你的要求） ----------------
    figure;
    loglog(f_vec, mag_est, 'b', 'LineWidth', 1.5); hold on;
    loglog(f_vec, mag_th , 'r--', 'LineWidth', 1.5); hold off;
    grid on;
    xlabel('Frequency (Hz)');
    ylabel('Magnitude of CPSD');
    title('Ensemble-Averaged CPSD vs. Theoretical (Log-Log Scale)');
    legend('Average CPSD (Welch)', 'Theoretical CPSD');

    figure;
    plot(f_vec, mag_est, 'b', 'LineWidth', 1.5); hold on;
    plot(f_vec, mag_th , 'r--', 'LineWidth', 1.5); hold off;
    grid on;
    xlabel('Frequency (Hz)');
    ylabel('Magnitude of CPSD (Linear Scale)');
    title('Ensemble-Averaged CPSD vs. Theoretical (Linear Scale)');
    legend('Average CPSD (Welch)', 'Theoretical CPSD');
end