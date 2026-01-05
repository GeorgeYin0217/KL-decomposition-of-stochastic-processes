function [R_t_v, fig_psd_freq, fig_psd_omega, fig_autocorr] = compute_psd(S_omega, num, f_s, plot_all)
% compute_psd_autocorr 计算给定功率谱密度函数的自相关函数并绘制图像
% 输入:
%   S_omega    - 符号函数形式的功率谱密度 (单位: rad/s)
%   num        - 计算点数 (时域频域离散点数量)
%   f_s        - 采样频率 (每秒计算点数)
%   plot_all   - (可选)如果设置为 false，则只绘制自相关函数图像 (默认值: true)
% 输出:
%   R_t_v      - 计算得到的自相关函数前半部分数组
%   fig_psd_freq - 绘制的 PSD 频率图像句柄
%   fig_psd_omega - 绘制的 PSD 角频率图像句柄
%   fig_autocorr - 绘制的自相关函数图像句柄

    % 默认参数值
    if nargin < 4 || isempty(plot_all)
        plot_all = true;  % 默认绘制所有图像
    end

    % 计算频率范围和角频率范围
    N = num * 2;  % 总点数（偶数）
    freq_psd = linspace(-f_s/2, f_s/2, N); % 频率向量，不包含零
    omega_psd = 2 * pi * freq_psd;         % 角频率向量
    df = abs(freq_psd(1) - freq_psd(2));   % 频率间隔
    t_max = N / f_s;                       % 最大时间值

    % 计算正频率部分的功率谱密度
    syms omega
    omega_pos = omega_psd(N/2 + 1:end);   % 正频率部分（从第一个正频率开始）
    S_omega_pos = double(subs(S_omega, omega, omega_pos)); % 正频率功率谱
    % S_omega_psd = double(subs(S_omega, omega, omega_psd)); % 正频率功率谱
    % 构造完整的对称功率谱
    S_omega_psd = zeros(1, N);            % 初始化完整功率谱
    S_omega_psd(N/2 + 1:end) = S_omega_pos; % 填充正频率部分
    S_omega_psd(1:N/2) = conj(fliplr(S_omega_pos)); % 负频率部分对称
    % 使用逆傅里叶变换计算自相关函数
    R_t_full =(ifft(ifftshift(S_omega_psd), num*2 ) * num*2  * 2*pi*df); 
    R_t_v = R_t_full(1:num);  % 返回 R_t 的前半部
    % 绘制自相关函数 R(t) (使用完整的 R_t)
    N_new = length(R_t_full);
    t_new = linspace(-t_max / 2, t_max / 2, N_new);  % 使用完整的 R_t 对应的时间轴

    if plot_all
        S_freq = 2 * pi * subs(S_omega, omega, 2 * pi * f);  % 转换为频率功率谱
        S_freq_psd = double(subs(S_freq, f, freq_psd));       % 计算频率对应的功率谱密度

        % 绘制 PSD 函数结果(Hz)
        fig_psd_freq = figure;
        plot(freq_psd, S_freq_psd, 'b-', 'LineWidth', 1);
        xlabel('Frequency (Hz)', 'FontSize', 12);
        ylabel('S(f)', 'FontSize', 12);
        title('功率谱密度 (PSD)', 'FontSize', 14);
        grid on;
        xlim([freq_psd(1), freq_psd(end)]);
        ylim([0, max(S_freq_psd) * 1.1]);

        % 绘制 PSD 函数结果(ω)
        fig_psd_omega = figure;
        plot(omega_psd, S_omega_psd, 'b-', 'LineWidth', 1);
        xlabel('\omega (rad/s)', 'FontSize', 12); % x 轴标签 (角频率)
        ylabel('S(\omega)', 'FontSize', 12);    % y 轴标签 (功率谱密度)
        title('功率谱密度 (PSD)', 'FontSize', 14); % 图标题
        grid on;
        xlim([omega_psd(1), omega_psd(end)]);
        ylim([0, max(S_omega_psd) * 1.1]);
        fig_autocorr = figure;
        plot(t_new, fftshift(R_t_full), 'r-', 'LineWidth', 1);
        hold on;
        scatter(t_new(N_new / 2 + 1), R_t_full(1), 'filled', 'r'); % 添加第一个点的值
        text(t_new(1), R_t_v(1), sprintf('R(0) = %.3f', R_t_full(1)), 'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'right');
        xlabel('Time (t)', 'FontSize', 12);
        ylabel('Autocorrelation R(t)', 'FontSize', 12);
        title('相关函数', 'FontSize', 14);
        grid on;
    else
        fig_psd_freq = [];
        fig_psd_omega = [];
        fig_autocorr = [];
    end
end
