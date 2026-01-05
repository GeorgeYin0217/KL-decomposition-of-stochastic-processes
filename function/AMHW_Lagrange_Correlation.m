function [Rho_t, temporal_term, spatial_term] = AMHW_Lagrange_Correlation(points, t, theta, v)
% AMHW 时空相关函数（基于拉格朗日距离）
% 输入：
%   points: n*2 矩阵，每行是点的 (x, y) 坐标
%   t: nt*1 向量，表示时间网格
%   theta: 参数向量 [b_S, c_S, b_T, c_T, theta_param]
%   v: n*2 矩阵，每行是点的平移向量 (v_x, v_y)
% 输出：
%   如果 theta_param = 0（可分离）：
%     Rho_t: 空矩阵
%     temporal_term: nt*nt 时间协方差矩阵
%     spatial_term: n*n 空间协方差矩阵
%   如果 theta_param != 0（不可分离）：
%     Rho_t: (n*nt)*(n*nt) SEM加权的时空协方差矩阵，索引按空间优先
%     temporal_term: 空矩阵
%     spatial_term: 空矩阵

%% 提取参数
b_S = theta(1);         % 空间尺度参数
c_S = theta(2);         % 空间形状参数
b_T = theta(3);         % 时间尺度参数
c_T = theta(4);         % 时间形状参数
theta_param = theta(5); % 交互参数

%% 输入验证
n = size(points, 1);
nt = length(t);
if size(points, 2) ~= 2 || size(v, 1) ~= n || size(v, 2) ~= 2
    error('坐标点和位移向量必须是 n*2 矩阵');
end
if size(t, 2) ~= 1
    error('时间 t 必须是 nt*1 向量');
end
if length(theta) ~= 5
    error('参数向量 theta 必须包含 5 个元素');
end

%% 根据 theta_param 和 v 判断是否可分离
if abs(theta_param) < 1e-10 && all(v(:) == 0) % 可分离情况
    % 初始化输出
    Rho_t = [];

    % 计算欧几里得距离（无时间项）
    Delta = pdist2(points, points);

    % 计算空间协方差矩阵
    spatial_term = exp(-(Delta/b_S).^c_S); % n*n 矩阵

    % 计算时间协方差矩阵
    tau = abs(t - t'); % nt*nt 矩阵，时间间隔
    temporal_term = exp(-(tau/b_T).^c_T); % nt*nt 矩阵

else % 不可分离情况
    % 初始化输出
    temporal_term = [];
    spatial_term = [];
    % 计算时空协方差矩阵 Rho_t（按时间块）
    N = n * nt; % 总点数
    Rho_t = zeros(N, N);

    % 预计算时间分量
    tau = abs(t - t'); % nt*nt 矩阵，时间间隔
    temporal_all = exp(-(tau/b_T).^c_T); % nt*nt 矩阵
    % 按时间块计算（m, p），仅下三角 (p <= m)
    for m = 1:nt
        for p = 1:m % 仅计算下三角时间块
            % 时间间隔
            tau_mp = abs(t(m) - t(p)); % 标量，|t_m - t_p|
            % 时间项
            t_term = temporal_all(m,p);

            % sub_block = zeros(n, n); % 当前时间块的 n*n 矩阵
            points_current = points-tau_mp.*v; % 当前向量
            Delta = pdist2(points_current, points); % 欧几里得距离
            % 空间项
            s_term = exp(-(Delta/b_S).^c_S);
            % 分母
            denom = 1 - theta_param * (1 - s_term) .* (1 - t_term);

            sub_block = (s_term .* t_term) ./ denom;

            % 映射到 Rho_t 的子块
            row_idx = (1:n) + (m-1)*n; % 行索引：(m-1)*n + 1 到 m*n
            col_idx = (1:n) + (p-1)*n; % 列索引：(p-1)*n + 1 到 p*n
            Rho_t(row_idx, col_idx) = sub_block;
            Rho_t(col_idx, row_idx) = sub_block';
        end
    end
end
end