function [epsilon,var_XM] = compute_discretization_error_2D(lambda, V, R)
% COMPUTE_DISCRETIZATION_ERROR 计算每个点的离散化误差
%
% 输入参数：
%   lambda: 特征值向量，大小 [k, 1] 或 [1, k]，存储特征值 lambda_i
%   V: 特征向量矩阵，大小 [n, k]，V(u,i) 表示 phi_i(u)
%   R: 协方差矩阵，大小 [n, n]，对角线 R(u,u) 表示点 u 处的方差 sigma^2(u)
%
% 输出参数：
%   epsilon: 离散化误差向量，大小 [n, 1]，epsilon(u) 表示点 u 处的误差
%
% 公式：
%   epsilon(u) = 1 - sum(lambda_i * phi_i(u)^2) / sigma^2(u)
%   其中 sigma^2(u) 从 R 的对角线提取

% 输入验证
k = length(lambda);
if size(V, 2) ~= k
    error('Number of columns in V must match the length of lambda.');
end
if size(R, 1) ~= size(R, 2)
    error('R must be a square matrix.');
end
if size(V, 1) ~= size(R, 1)
    error('Number of rows in V must match the size of R.');
end

% 提取方差向量 sigma^2(u) 从协方差矩阵 R 的对角线
sigma2 = diag(R);
if any(sigma2 <= 0)
    error('Variance values (diagonal of R) must be positive.');
end

% 确保 lambda 是列向量
lambda = lambda(:);

% 计算分子：sum(lambda_i * phi_i(u)^2)
% V(:,i) 是 phi_i，V(u,i) 是 phi_i(u)
phi_squared = V.^2; % 每个 phi_i(u)^2，大小 [n, k]
var_XM = phi_squared * lambda; % sum(lambda_i * phi_i(u)^2)，大小 [n, 1]

% 计算离散化误差
epsilon = 1 - var_XM ./ sigma2;

% 确保输出是列向量
epsilon = epsilon(:);

end