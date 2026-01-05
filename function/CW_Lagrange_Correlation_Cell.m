function [Rho_t_cell, temporal_term, spatial_term] = CW_Lagrange_Correlation_Cell(points, t, theta, ...
    w1, w2, center_xy, omega, kappa)
% CW_Lagrange_Correlation_Cell  基于“线性流映射+漩涡各向异性”的 CW 核协方差（Cell 版）
% -------------------------------------------------------------------------
% 时空相关核（CW 核）：
%   ρ_CW(δ, τ; θ) = ( exp(θ (δ/b_S)^{c_S}) + exp(θ (τ/b_T)^{c_T}) - 1 )^{-1/θ}
% θ→0 极限（可分离乘积）：
%   ρ(δ, τ; 0) = exp( - (δ/b_S)^{c_S} ) * exp( - (τ/b_T)^{c_T} )
%
% “距离 δ”的构造：
%   1) 先对时刻 j 的点集 points 应用拉格朗日流映射得到 i 时刻的点集：
%        Pi = lagrangian_flow_map(points, (t(i)-t(j)), w1, w2, center_xy)
%      （线性速度场的精确矩阵指数解）
%   2) 对 Pi 与 Pj=points 分别施加漩涡各向异性变换：
%        Pi_tilde = swirl_anisotropy(Pi, omega, kappa, center_xy)
%        Pj_tilde = swirl_anisotropy(points, omega, kappa, center_xy)
%   3) 用 δ_ij = pdist2(Pi_tilde, Pj_tilde) 进入核函数。
%
% 输入：
%   points     : n×2，空间网格点
%   t          : nt×1，时间网格（列向量）
%   theta      : 1×5，[b_S, c_S, b_T, c_T, theta_param]（CW 的尺度/形状/θ）
%   w1, w2     : 线性速度场权重
%   center_xy  : 1×2，中心 (x0, y0)
%   omega      : 漩涡角权重
%   kappa      : 漩涡尺度
%
% 输出（与既有接口保持一致）：
%   若 |θ|<tol 且 w1=w2=0（无流）：返回分离的 S/T，Rho_t_cell=[]
%     spatial_term  = exp( - (Δ~/b_S)^{c_S} )，Δ~ 用一次性的静态漩涡变换计算
%     temporal_term = exp( - (τ /b_T)^{c_T} )
%   否则：返回 cell(nt,nt)，每个单元为 n×n 协方差矩阵（考虑流与漩涡）
% -------------------------------------------------------------------------

% ---- 解析参数 ----
t = t(:);
b_S = theta(1);  c_S = theta(2);
b_T = theta(3);  c_T = theta(4);
theta_param = theta(5);

n  = size(points, 1);
nt = numel(t);

if size(points,2) ~= 2
    error('points 必须为 n×2 矩阵');
end
if ~(b_S>0 && c_S>0 && b_T>0 && c_T>0)
    error('b_S, c_S, b_T, c_T 必须为正数');
end

tol = 1e-10;
isThetaZero = abs(theta_param) < tol;
isNoFlow    = (abs(w1) < tol) && (abs(w2) < tol);

% ===============================
% 分支 A：θ≈0 且无流（可分离，返回 S/T，效率更高）
% 仍保留“静态漩涡各向异性”，只需计算一次空间 Δ~
% ===============================
if isThetaZero && isNoFlow
    % 漩涡各向异性：静态一次
    P_swirl = swirl_anisotropy(points, omega, kappa, center_xy);  % n×2
    Delta   = pdist2(P_swirl, P_swirl);                           % n×n
    spatial_term  = exp( - (Delta./b_S).^c_S );                   % n×n

    tau = abs(t - t.');                                           % nt×nt
    temporal_term = exp( - (tau./b_T).^c_T );                     % nt×nt

    Rho_t_cell = [];
    return
end

% 其余情况：走 cell 版（考虑流 + 漩涡）
temporal_term = [];
spatial_term  = [];
Rho_t_cell    = cell(nt, nt);

% 预计算时间差矩阵
tau_all = abs(t - t.');   % nt×nt

if isThetaZero
    % ===============================
    % 分支 B：θ≈0，有流或需要逐对处理 → 可分离乘积形式（但 δ_ij 逐对计算）
    % ===============================
    % 时间项（标量）矩阵
    T_all = exp( - (tau_all./b_T).^c_T );   % nt×nt

    for i = 1:nt
        for j = 1:i
            dt_ij = t(i) - t(j);
            % 先做流映射，再做漩涡
            Pi = lagrangian_flow_map_swirl(points, dt_ij, w1, w2, center_xy);
            Pj = points;

            Pi_tilde = swirl_anisotropy(Pi, omega, kappa, center_xy);
            Pj_tilde = swirl_anisotropy(Pj, omega, kappa, center_xy);

            Delta_ij = pdist2(Pi_tilde, Pj_tilde);              % n×n
            S_ij = exp( - (Delta_ij./b_S).^c_S );               % n×n
            t_term = T_all(i, j);                               % 标量

            R_ij = S_ij .* t_term;                              % 可分离乘积
            Rho_t_cell{i, j} = R_ij;
            if i ~= j, Rho_t_cell{j, i} = R_ij.'; end           % 转置填充
        end
    end

else
    % ===============================
    % 分支 C：θ≠0，一般 CW 核（逐对 δ 与 τ）
    % ===============================
    T_all = exp( theta_param * (tau_all./b_T).^c_T );   % nt×nt

    for i = 1:nt
        for j = 1:i
            dt_ij = t(i) - t(j);
            % 先做流映射，再做漩涡
            Pi = lagrangian_flow_map(points, dt_ij, w1, w2, center_xy);
            Pj = points;

            Pi_tilde = swirl_anisotropy(Pi, omega, kappa, center_xy);
            Pj_tilde = swirl_anisotropy(Pj, omega, kappa, center_xy);

            Delta_ij = pdist2(Pi_tilde, Pj_tilde);                % n×n
            S_ij = exp( theta_param * (Delta_ij./b_S).^c_S );     % n×n
            t_term = T_all(i, j);                                 % 标量

            % CW 组合： (S_ij + t_term - 1)^(-1/θ)
            R_ij = ( S_ij + t_term - 1 ).^(-1/theta_param);       % n×n

            Rho_t_cell{i, j} = R_ij;
            if i ~= j, Rho_t_cell{j, i} = R_ij.'; end             % 转置填充
        end
    end
end
end
