function plot_psd(S_freq, X_t_samples, f_s, window_length, noverlap, nfft, varargin)
% plot_psd - 绘制 Welch 估计的集合平均 PSD 和理论 PSD 的对数和线性比较图

% 注意,Welch绘制的是Hz下的单边谱,所以应当输入双边S_freq且在函数内对其乘以2

% 输入参数：
%   S_freq       - 理论 PSD 的符号函数,自变量需要为f
%   X_t_samples  - 样本矩阵
%   f_s          - 采样频率
%   window_length - 窗函数长度,取2的n次方,其值应当小于nfft的1/8
%   noverlap     - 重叠样本数,窗函数长度的一半
%   nfft         - FFT 点数,等于计算点个数
%   varargin     - 可选参数：窗函数类型 (默认 Hamming 窗)

% 输出：
%   绘制两幅图：
%     1. 对数坐标下的集合平均 Welch PSD 和理论 PSD 比较
%     2. 线性坐标下的集合平均 Welch PSD 和理论 PSD 比较

    % 窗函数处理
    if isempty(varargin)
        window = hamming(window_length); % 默认窗函数：Hamming 窗，长度由 window_length 决定
    else
        window = varargin{1}; % 用户自定义窗函数
    end

    % 获取信号数量 (m)
    [num_signals, ~] = size(X_t_samples);

    % 初始化存储每个信号的 PSD
    all_psd = zeros(nfft/2 + 1, num_signals);

    % 对每个信号计算 PSD
    for i = 1:num_signals
        [Pxx, f_1] = pwelch(X_t_samples(i, :)', window, noverlap, nfft, f_s);
        all_psd(:, i) = Pxx; % 存储当前信号的 PSD
    end

    % 计算集合平均 PSD
    avg_psd = mean(all_psd, 2); % 对所有信号的 PSD 求平均
    syms f
    % 计算理论 PSD
    theoretical_PSD = 2*double(subs(S_freq,f,f_1)); % 替换符号变量 f 为 f_1

    % 绘制对数坐标下的集合平均 PSD 比较图
    figure;
    loglog(f_1, avg_psd, 'b', 'LineWidth', 1.5); % 集合平均 Welch PSD
    hold on;
    loglog(f_1, theoretical_PSD, 'r--', 'LineWidth', 1.5); % 理论 PSD
    hold off;
    grid on;
    xlabel('Frequency (Hz)');
    ylabel('Power/Frequency');
    title('Ensemble-Averaged Power Spectral Density (Log-Log Scale)');
    legend('Average PSD (Welch)', 'Theoretical PSD');

    % 绘制线性坐标下的集合平均 PSD 比较图
    figure;
    plot(f_1, avg_psd, 'b', 'LineWidth', 1.5); % 集合平均 Welch PSD
    hold on;
    plot(f_1, theoretical_PSD, 'r--', 'LineWidth', 1.5); % 理论 PSD
    hold off;
    grid on;
    xlabel('Frequency (Hz)');
    ylabel('Power/Frequency (Linear Scale)');
    title('Ensemble-Averaged Power Spectral Density (Linear Scale)');
    legend('Average PSD (Welch)', 'Theoretical PSD');
end

