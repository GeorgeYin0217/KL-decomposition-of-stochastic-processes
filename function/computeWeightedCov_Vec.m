function [Mu, Cov] = computeWeightedCov_Vec(covVecHandles, muHandles, coords)
% 向量化计算协方差（仅存储下三角 i>=j）
% 输入:
%   covVecHandles{i,j}(Mu_i, Mu_j, Dx, Dy) -> n×n 协方差块（仅需提供 i>=j 的句柄）
%   muHandles{i}(coords)                   -> n×1 均值向量
%   coords: n×2 [x,y]
% 输出:
%   Mu  : M×1 cell, 每个为 n×1
%   Cov : M×M cell, 仅下三角(i>=j)为 n×n，上三角置 []

    n = size(coords,1);
    M = numel(muHandles);

    x  = coords(:,1);
    y  = coords(:,2);
    Dx = abs(x - x.');   % n×n
    Dy = abs(y - y.');   % n×n

    % 1) 均值向量
    Mu = cell(M,1);
    for i = 1:M
        Mu{i} = muHandles{i}(coords);   % n×1
    end

    % 2) 协方差：仅存下三角，上三角置空
    Cov = cell(M,M);
    for i = 1:M
        % 先清空上三角
        for j = i+1:M
            Cov{i,j} = [];
        end
        % 计算下三角与对角
        for j = 1:i
            Cov{i,j} = covVecHandles{i,j}(Mu{i}, Mu{j}, Dx, Dy);  % n×n
        end
    end
end
