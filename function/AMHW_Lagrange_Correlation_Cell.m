function [Rho_t_cell, temporal_term, spatial_term] = AMHW_Lagrange_Correlation_Cell(points, t, theta, v)
% AMHW_LAGRANGE_CORRELATION_CELL
% —— 基于“刚体拉格朗日平移”的 AMHW 时空相关（Cell 版，无各向异性变换）——
%
% 核函数（AMHW 核）：
%   ρ_AMHW(δ, τ; θ) = [ exp( - (δ/b_S)^c_S ) * exp( - (τ/b_T)^c_T ) ] ...
%                      / [ 1 - θ * (1 - exp( - (δ/b_S)^c_S )) * (1 - exp( - (τ/b_T)^c_T )) ]
% 当 θ → 0 时取极限：ρ(δ, τ; 0) = exp( - (δ/b_S)^c_S ) * exp( - (τ/b_T)^c_T )（可分离乘积）
%
% 本函数仅考虑“刚体拉格朗日位移”（无各向异性扭转）：
%   对给定的两时刻 t(i), t(j)，用常向量速度 v 实现位移：
%     P_i = P_j + (t(i)-t(j)) * v
%   其中 v 可为：
%     - 1×2（或 2×1）：对所有点广播相同的位移向量
%     - n×2          ：为每个点提供各自的位移向量
%
% 输入：
%   points : n×2，每行 (x,y)
%   t      : nt×1 时间网格（列向量）
%   theta  : 1×5 参数向量 [b_S, c_S, b_T, c_T, theta_param]
%            其中 b_S,c_S 为空间尺度/形状；b_T,c_T 为时间尺度/形状；theta_param=θ
%   v      : 1×2 / 2×1 / n×2 的位移向量（常速度；刚体平移）
%
% 输出（与既有接口保持一致）：
%   1) 若 |θ|<tol 且 v==0（无位移）：
%        Rho_t_cell   = []
%        temporal_term= nt×nt，T = exp( - (τ/b_T)^c_T )
%        spatial_term = n×n ， S = exp( - (Δ/b_S)^c_S )
%      （如需完整相关，可在外部组合 R = S .* T）
%   2) 若 |θ|<tol 且 v≠0（可分离极限 + 刚体平移）：
%        Rho_t_cell{i,j} = S_ij .* T_ij，S_ij 基于 Δ_ij=dist(P + (t_i-t_j)*v, P)
%        temporal_term = []；spatial_term = []
%   3) 若 θ≠0（一般 AMHW + 刚体平移）：
%        Rho_t_cell{i,j} = (S_ij .* T_ij) ./ (1 - θ*(1 - S_ij).*(1 - T_ij))
%        temporal_term = []；spatial_term = []
%
% 备注：
%   - 与含“速度场线性流映射/漩涡各向异性”的版本不同，此处仅做“刚体平移”。
%   - 为数值稳健性，使用上/下三角计算并对称填充（转置）。
%
% 作者：你现在的项目改造版本

%% —— 参数与输入检查 ——
t = t(:);                           % 统一列向量
b_S = theta(1); c_S = theta(2);
b_T = theta(3); c_T = theta(4);
theta_param = theta(5);

n  = size(points, 1);
nt = numel(t);

if size(points,2) ~= 2
    error('points 必须为 n×2 矩阵');
end
if ~(b_S>0 && c_S>0 && b_T>0 && c_T>0)
    error('b_S, c_S, b_T, c_T 必须为正数');
end

% 规范化 v：接受 1×2 / 2×1 / n×2
if isvector(v) && numel(v)==2
    v = reshape(v,1,2);                 % 变成 1×2
elseif size(v,2)==2 && size(v,1)==n
    % n×2，逐点位移
else
    error('v 必须为 1×2、2×1 或 n×2（与 points 行数一致）');
end

% 广播成 n×2（若 v 是 1×2）
if size(v,1)==1
    V = repmat(v, n, 1);                % n×2，所有点相同位移向量
else
    V = v;                               % n×2，逐点位移向量
end

tol = 1e-10;
isThetaZero = abs(theta_param) < tol;
isVZero     = all(abs(V(:)) < tol);

%% —— 分支 1：θ≈0 且 v==0 → 可分离（返回 S/T） ——
if isThetaZero && isVZero
    % 空间距离（同一时刻，无位移）
    Delta = pdist2(points, points);                  % n×n
    spatial_term  = exp( - (Delta./b_S).^c_S );      % n×n

    % 时间差
    tau = abs(t - t.');                              % nt×nt
    temporal_term = exp( - (tau./b_T).^c_T );        % nt×nt

    Rho_t_cell = [];
    return
end

%% —— 其余情况：返回 cell（考虑刚体平移） ——
temporal_term = [];
spatial_term  = [];
Rho_t_cell    = cell(nt, nt);

% 预计算时间差矩阵
tau_all = abs(t - t.');                              % nt×nt

if isThetaZero
    % ===============================
    % 分支 2：θ≈0 & v≠0 —— 可分离乘积（但 Δ_ij 需随 dt 更新）
    % ===============================
    T_all = exp( - (tau_all./b_T).^c_T );           % nt×nt（标量时间项）

    for i = 1:nt
        for j = 1:i
            dt_ij = t(i) - t(j);                    % 标量时间差（可正可负）
            % 刚体平移：P_i = P + dt_ij * V
            Pi = points - dt_ij * V;                % n×2
            Pj = points;                             % n×2

            % 距离矩阵 Δ_ij（两套点集）
            Delta_ij = pdist2(Pi, Pj);              % n×n
            S_ij = exp( - (Delta_ij./b_S).^c_S );   % n×n
            t_term = T_all(i, j);                   % 标量

            R_ij = S_ij .* t_term;                  % 可分离乘积
            Rho_t_cell{i, j} = R_ij;
            if i ~= j, Rho_t_cell{j, i} = R_ij.'; end
        end
    end

else
    % ===============================
    % 分支 3：θ≠0 —— 一般 AMHW 核 + 刚体平移
    % ===============================
    T_all = exp( - (tau_all./b_T).^c_T );           % nt×nt（标量时间项）

    for i = 1:nt
        for j = 1:i
            dt_ij = t(i) - t(j);
            Pi = points - dt_ij * V;                % 刚体平移
            Pj = points;

            Delta_ij = pdist2(Pi, Pj);              % n×n
            S_ij = exp( - (Delta_ij./b_S).^c_S );   % n×n
            t_term = T_all(i, j);                   % 标量

            % AMHW 组合：R = (S .* T) ./ (1 - θ*(1 - S).*(1 - T))
            denom = 1 - theta_param * (1 - S_ij) .* (1 - t_term);
            R_ij  = (S_ij .* t_term) ./ denom;

            Rho_t_cell{i, j} = R_ij;
            if i ~= j, Rho_t_cell{j, i} = R_ij.'; end
        end
    end
end
end
