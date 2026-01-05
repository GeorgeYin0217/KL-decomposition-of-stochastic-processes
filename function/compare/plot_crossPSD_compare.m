function avg_cpsd=plot_crossPSD_compare(S_freq, X_t_samples1, X_t_samples2, f_s, window_length, noverlap, nfft, varargin)
% plot_cpsd - 绘制 Welch 估计的集合平均互功率谱 (CPSD) 和理论互功率谱的对数及线性比较图
%
% 注意,Welch绘制的是Hz下的单边谱,所以应当输入双边S_freq且在函数内对其乘以2
%
% 输入参数：
%   S_freq        - 理论互功率谱的符号函数,自变量需要为f,双边谱
%   X_t_samples1  - 样本矩阵1
%   X_t_samples2  - 样本矩阵2
%   f_s           - 采样频率
%   window_length - 窗函数长度,取2的n次方,其值越小结果越平滑,越大分辨率越高
%   noverlap      - 重叠样本数,窗函数长度的一半
%   nfft          - FFT 点数,等于计算点个数
%   varargin      - 可选参数：窗函数类型 (默认 Hamming 窗)
%
% 输出：
%   绘制两幅图：
%     1. 对数坐标下的集合平均 Welch CPSD 和理论 CPSD 比较
%     2. 线性坐标下的集合平均 Welch CPSD 和理论 CPSD 比较

    % 窗函数处理
    if isempty(varargin)
        window = hamming(window_length); % 默认窗函数：Hamming 窗，长度由 window_length 决定
    else
        window = varargin{1}; % 用户自定义窗函数
    end

    % 获取信号数量 (m)
    [num_signals1, ~] = size(X_t_samples1);
    [num_signals2, ~] = size(X_t_samples2);

    % 检查信号数量是否一致
    if num_signals1 ~= num_signals2
        error('两个样本矩阵的信号数量必须相等！');
    end

    % 初始化存储每对信号的 CPSD
    all_cpsd = zeros(nfft/2 + 1, num_signals1);

    % 开始并行计算
    for i = 1:num_signals1
        [Pxy, f_1] = cpsd(X_t_samples1(i, :)', X_t_samples2(i, :)',window, noverlap, nfft, f_s);
        all_cpsd(:, i) = Pxy; % 存储当前信号对的 CPSD
    end

    % 计算集合平均 CPSD
    avg_cpsd = mean(all_cpsd, 2); % 对所有信号对的 CPSD 求平均

    % 计算理论互功率谱
    syms f
    theoretical_CPSD = 2*double(subs(S_freq, f, f_1)); % 替换符号变量 f 为 f_1

    % % 绘制对数坐标下的集合平均 CPSD 比较图
    % figure;
    % loglog(f_1, abs(avg_cpsd), 'b', 'LineWidth', 1.5); % 集合平均 Welch CPSD (幅值)
    % hold on;
    % loglog(f_1, abs(theoretical_CPSD), 'r--', 'LineWidth', 1.5); % 理论 CPSD (幅值)
    % hold off;
    % grid on;
    % xlabel('频率 (Hz)');
    % ylabel('S(\omega) (m^2/s^3)');
    % % legend('Average CPSD (Welch)', 'Theoretical CPSD');

    % 绘制线性坐标下的集合平均 CPSD 比较图
    figure;
    plot(f_1, abs(avg_cpsd), 'b', 'LineWidth', 1.5); % 集合平均 Welch CPSD (幅值)
    hold on;
    plot(f_1, abs(theoretical_CPSD), 'r--', 'LineWidth', 1.5); % 理论 CPSD (幅值)
    hold off;
    grid on;
    xlabel('频率 (Hz)');
    ylabel('S(\omega) (m^2/s^3)');
    % title('Ensemble-Averaged Cross Power Spectral Density (Linear Scale)');
    % legend('Average CPSD (Welch)', 'Theoretical CPSD');
end