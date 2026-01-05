function [avg_cpsd, f_welch, theoretical_CPSD_at_t_eval] = plot_crossPSD_nonstationary(assemble_S_matrix_func, idx1, idx2, t_eval, X_t_samples, fs, window_length, noverlap, nfft, varargin)
% plot_time_varying_cpsd - 绘制 Welch 估计的集合平均(互)功率谱 (CPSD/PSD)
%                          与指定时刻的理论(互)功率谱的比较图。
%
% 输入参数：
%   assemble_S_matrix_func - 函数句柄，输入 omega (rad/s) 和 t (s)，
%                            输出 n_points x n_points 的理论功率谱 *矩阵* S(omega, t)
%                            (假设为双边谱定义)。
%   idx1          - 第一个过程的索引 (对应 X_t_samples 的第一维)。
%   idx2          - 第二个过程的索引 (idx1=idx2 时为自功率谱 PSD)。
%   t_eval        - 用于计算理论谱的特定时间点 (s)。
%   X_t_samples   - 3D 样本矩阵 (n_points x n_samples x n_time)。
%   fs            - 采样频率 (Hz)。
%   window_length - Welch 窗函数长度 (建议 2 的幂次)。
%   noverlap      - Welch 重叠样本数 (通常为 window_length / 2)。
%   nfft          - Welch FFT 点数 (控制频率分辨率)。
%   varargin      - 可选参数：窗函数类型 (例如 hamming(window_length))，
%                   默认为 Hamming 窗。
%
% 输出：
%   avg_cpsd      - 集合平均后的 Welch 估计 CPSD/PSD (单边谱)。
%   f_welch       - avg_cpsd 对应的频率向量 (Hz)。
%   theoretical_CPSD_at_t_eval - 在 t_eval 计算的理论 CPSD/PSD (单边谱)。
%   (并绘制对数和线性坐标下的比较图)

    % --- 输入检查和参数准备 ---
    [n_points, num_samples, num_t] = size(X_t_samples);

    if idx1 < 1 || idx1 > n_points || idx2 < 1 || idx2 > n_points
        error('索引 idx1 或 idx2 超出范围 [1, %d]。', n_points);
    end

    if isempty(varargin)
        window = hamming(window_length); % 默认 Hamming 窗
    elseif isscalar(varargin{1}) && isnumeric(varargin{1}) % Allow specifying window by length only
        window = hamming(varargin{1});
    elseif isvector(varargin{1}) % User provided window vector
         window = varargin{1};
         if length(window) ~= window_length
             warning('Provided window vector length differs from window_length parameter. Using provided vector length.');
             window_length = length(window); % Adjust window_length if vector provided
         end
    else
        error('无法识别的窗函数参数。请提供窗向量或省略以使用默认 Hamming 窗。');
    end
    
    % 确保 nfft 至少和 window_length 一样长
    nfft = max(nfft, window_length);

    % 从 3D 数组中提取所需的时程数据
    % signals1/signals2 的维度将是: num_samples x num_t
    signals1 = squeeze(X_t_samples(idx1, :, :));
    signals2 = squeeze(X_t_samples(idx2, :, :));

    % 如果只有一个样本，squeeze 后可能变成行向量，确保是 num_samples x num_t
    if num_samples == 1 && num_t > 1
        signals1 = signals1(:).'; % 转为 1 x num_t
        signals2 = signals2(:).';
    end
    
    % 初始化存储每个样本的 CPSD
    % cpsd 返回 nfft/2 + 1 个点
    num_freq_points = nfft/2 + 1;
    all_cpsd = zeros(num_freq_points, num_samples);
    f_welch = []; % 初始化频率向量

    % --- 计算每个样本的 CPSD 并进行集合平均 ---
    fprintf('计算 %d 个样本的 Welch CPSD (%d, %d)...\n', num_samples, idx1, idx2);
    for i = 1:num_samples
        % cpsd 需要列向量输入
        [Pxy_i, f_temp] = cpsd(signals1(i, :)', signals2(i, :)', window, noverlap, nfft, fs);
        
        if isempty(f_welch)
            f_welch = f_temp; % 存储第一个频率向量
        end
        all_cpsd(:, i) = Pxy_i; % 存储当前样本的 CPSD
    end

    % 计算集合平均 CPSD
    avg_cpsd = mean(all_cpsd, 2); % 沿样本维度求平均
    % fprintf('集合平均 CPSD 计算完成。\n');

    % --- 计算指定时刻的理论 CPSD ---
    % fprintf('计算 t = %.2f s 时的理论 CPSD (%d, %d)...\n', t_eval, idx1, idx2);
    
    % 定义一个内部句柄，用于获取特定 (idx1, idx2) 的理论谱值
    get_theoretical_Sjk = @(omega, t) ...
        get_Sjk_element(assemble_S_matrix_func, omega, t, idx1, idx2);

    % 将 Welch 的频率 f (Hz) 转换为角频率 omega (rad/s)
    omega_welch = 2 * pi * f_welch;

    % 使用 arrayfun 计算理论谱在所有 omega_welch 和指定 t_eval 处的值
    theoretical_S_double_sided = arrayfun(get_theoretical_Sjk, omega_welch, repmat(t_eval, size(omega_welch)));

    % 将理论双边谱转换为单边谱以匹配 Welch 的输出
    % S_single(f) = 2 * S_double(omega=2*pi*f) for f > 0
    % S_single(0) = S_double(0)
    theoretical_CPSD_at_t_eval = theoretical_S_double_sided; % Start with double-sided values
    positive_freq_indices = find(f_welch > 1e-9); % Find indices for f > 0 (avoiding exact zero)
    theoretical_CPSD_at_t_eval(positive_freq_indices) = 2 * 2*pi*theoretical_CPSD_at_t_eval(positive_freq_indices);
    
    % 确保是列向量
    theoretical_CPSD_at_t_eval = theoretical_CPSD_at_t_eval(:);
    % fprintf('理论 CPSD 计算完成。\n');

    % --- 绘图 ---
    plot_title_suffix = sprintf('Process %d vs %d at t = %.2f s', idx1, idx2, t_eval);
    if idx1 == idx2
        plot_title_suffix = sprintf('Process %d PSD at t = %.2f s', idx1, t_eval);
        y_label_str = 'Magnitude of PSD';
    else
        y_label_str = 'Magnitude of CPSD';
    end

    % 绘制对数坐标比较图
    figure('Name', ['Log-Log PSD/CPSD Comparison ', plot_title_suffix]);
    loglog(f_welch, abs(avg_cpsd), 'b-', 'LineWidth', 1.5);
    hold on;
    loglog(f_welch, abs(theoretical_CPSD_at_t_eval), 'r--', 'LineWidth', 1.5);
    hold off;
    grid on;
    xlabel('Frequency (Hz)');
    ylabel(y_label_str);
    title(['Ensemble-Averaged vs Theoretical (Log-Log Scale) - ', plot_title_suffix]);
    legend('Average Estimated (Welch)', 'Theoretical');
    ylim_curr = ylim;
    if ylim_curr(1) <= 0 % Avoid zero or negative limits for log scale
       ylim([max(min(abs(avg_cpsd))/10, 1e-10), ylim_curr(2)]); % Adjust lower limit
    end


    % 绘制线性坐标比较图
    figure('Name', ['Linear PSD/CPSD Comparison ', plot_title_suffix]);
    plot(f_welch, abs(avg_cpsd), 'b-', 'LineWidth', 1.5);
    hold on;
    plot(f_welch, abs(theoretical_CPSD_at_t_eval), 'r--', 'LineWidth', 1.5);
    hold off;
    grid on;
    xlabel('Frequency (Hz)');
    ylabel([y_label_str, ' (Linear Scale)']);
    title(['Ensemble-Averaged vs Theoretical (Linear Scale) - ', plot_title_suffix]);
    legend('Average Estimated (Welch)', 'Theoretical');
    xlim([f_welch(1), f_welch(end)]);

end

% --- 内部辅助函数 ---
function Sjk = get_Sjk_element(assemble_func, omega, t, j, k)
    % 调用用户提供的函数计算整个 S 矩阵
    S_matrix = assemble_func(omega, t);
    % 提取 (j, k) 元素
    if j <= size(S_matrix, 1) && k <= size(S_matrix, 2)
        Sjk = S_matrix(j, k);
    else
        warning('Indices (j,k)=(%d,%d) out of bounds for S matrix at omega=%f, t=%f. Returning 0.', j, k, omega, t);
        Sjk = 0;
    end
end
