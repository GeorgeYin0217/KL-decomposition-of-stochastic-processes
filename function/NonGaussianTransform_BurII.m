function X_nonGaussian = NonGaussianTransform_BurII(current_samples, params, m)
% NonGaussianTransform_BurII
% 将高斯样本矩阵（k×n）转换为非高斯样本（Burr II 分位映射）
%
% 输入参数：
%   current_samples : k×n 矩阵（k 个样本，n 个空间点）
%   params          : 1×3 向量 [beta, gamma1, gamma2]
%   m               : 标准差，可为标量 / 1×n / k×n
%
% 输出参数：
%   X_nonGaussian   : k×n 非高斯样本矩阵
%
% 说明：
%   - 该变换是逐元素分位映射，不需要转置 current_samples；
%   - 为避免数值溢出，对分位 u 进行了(0,1)开区间的裁剪。

    %——基本检查——%
    if nargin < 3
        error('请输入 current_samples, params=[beta,gamma1,gamma2], m');
    end
    if numel(params) ~= 3
        error('params 必须为 [beta, gamma1, gamma2]');
    end
    [k, n] = size(current_samples);
    beta   = params(1);
    gamma1 = params(2);
    gamma2 = params(3);
    if abs(gamma1) < eps || abs(gamma2) < eps
        error('gamma1 与 gamma2 不能为 0');
    end

    %——构造与 current_samples 同维度的标准差矩阵——%
    if isscalar(m)
        sigma = repmat(m, k, n);
    elseif isrow(m) && numel(m) == n
        sigma = repmat(m, k, 1);
    elseif isequal(size(m), [k, n])
        sigma = m;
    else
        error('m 必须为标量、1×n 或 k×n');
    end

    %——Step 1：高斯 CDF（逐元素）——%
    U = normcdf(current_samples, 0, sigma);

    % 数值裁剪，避免 0/1
    eps_u = 1e-12;
    U = min(max(U, eps_u), 1 - eps_u);

    %——Step 2：Burr II 分位函数 Q(u)——%
    % Q(u) = beta * ( ((1 - u)^(-gamma1*gamma2) - 1) / gamma2 )^(1/gamma1)
    inner = ((1 - U).^(-gamma1 * gamma2) - 1) ./ gamma2;

    % 浮点误差保护：强制非负
    inner = max(inner, 0);

    %——输出——%
    X_nonGaussian = beta .* (inner .^ (1 ./ gamma1));
end
