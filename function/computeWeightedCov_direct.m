function [Mu, Cov] = computeWeightedCov_direct(covHandles, muHandles, R_m)
% COMPUTEWEIGHTEDCOV 计算加权协方差矩阵及均值（仅存储下三角 i>=j）
%
% 输入：
%   covHandles : M×M cell 数组，
%                covHandles{i,i}(x1,x2,y1,y2) 为第 i 个量的自协方差
%                covHandles{i,j}(x1,x2,y1,y2) 为第 i 与 j 的互协方差（只需 i<j 提供句柄）
%   muHandles  : M×1  cell 数组，
%                muHandles{i}(x1,x2) 为第 i 个量的均值
%   R_m        : n×4 矩阵 [x, y, w, J]（此处仅用到坐标列）
%
% 输出：
%   Mu  : M×1 cell，每个元素是 n×1 的均值向量
%   Cov : M×M cell，仅下三角 (i>=j) 存储协方差矩阵 n×n，其余位置置空 []

    n = size(R_m,1);
    M = numel(muHandles);

    % 坐标
    coords = R_m(:,1:2);   % n×2

    % 1) 计算均值
    Mu = cell(M,1);
    for i = 1:M
        mu_i = zeros(n,1);
        for p = 1:n
            x = coords(p,:);
            mu_i(p) = muHandles{i}( x(1), x(2) );
        end
        Mu{i} = mu_i;
    end

    % 2) 计算协方差，仅存储下三角
    Cov = cell(M,M);
    for i = 1:M
        % 先将上三角清空
        for j = i+1:M
            Cov{i,j} = [];
        end
        % 下三角与对角
        for j = 1:i
            % 非加权协方差矩阵（根据句柄计算）
            R_ij = zeros(n,n);
            for p = 1:n
                x = coords(p,:);
                for q = 1:n
                    y = coords(q,:);
                    R_ij(p,q) = covHandles{i,j}( x(1), x(2), y(1), y(2) );
                end
            end
            Cov{i,j} = R_ij;
        end
    end
end
