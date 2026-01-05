function stats = plot_MCKL_corr(X_t_samples, MeanVals, var_i, var_j)
% PLOT_MCKL_CORR 通用 KL 相关系数绘图（仅含局部和全局互相关分析）
%
% 输入：
%   X_t_samples : M×num_samples×n 数组，KL 模拟样本
%   MeanVals    : M×1 cell 数组，每个 cell 为对应变量的 n×1 深度趋势均值向量
%   var_i       : 要分析的第一个变量序号（1…M）
%   var_j       : 要分析的第二个变量序号（1…M）
%
% 输出：
%   stats       : 结构体，包含以下字段：
%       .r_local    : 1×n 各空间点上的 Pearson 互相关系数
%       .r_localmean: 局部互相关系数的平均值
%       .r_global   : 全域 Pearson 互相关系数（基于线性去趋势数据）
%       .r_detrend  : 去深度趋势后全域 Pearson 互相关系数

    % 提取维度
    num_samples = size(X_t_samples, 2);
    n           = size(X_t_samples, 3);
    
    % 提取模拟数据：num_samples×n
    X_i = squeeze(X_t_samples(var_i, :, :));   % num_samples×n
    X_j = squeeze(X_t_samples(var_j, :, :));   % num_samples×n
    
    % --- 局部互相关 (Local) ---
    r_local = zeros(1, n);
    for k = 1:n
        Ck = corrcoef(X_i(:, k), X_j(:, k));
        r_local(k) = Ck(1, 2);
    end
    r_localmean = mean(r_local);
    
    % --- 全域互相关 (Global) ---
    % 先对列去线性趋势
    Xi_lin = detrend(X_i, 'linear');
    Xj_lin = detrend(X_j, 'linear');
    vec_i  = Xi_lin(:);
    vec_j  = Xj_lin(:);
    Rg = corrcoef(vec_i, vec_j);
    r_global = Rg(1, 2);
    
    % --- 去深度趋势后全域互相关 (Detrended Global) ---
    mean_i = MeanVals{var_i};       % n×1
    mean_j = MeanVals{var_j};       % n×1
    % 扩展至 num_samples×n
    Mi = repmat(mean_i', num_samples, 1);
    Mj = repmat(mean_j', num_samples, 1);
    Xi_dt = X_i - Mi;
    Xj_dt = X_j - Mj;
    vec_id = Xi_dt(:);
    vec_jd = Xj_dt(:);
    Rd = corrcoef(vec_id, vec_jd);
    r_detrend = Rd(1, 2);
    
    % 打包输出
    stats.r_local     = r_local;
    stats.r_localmean = r_localmean;
    stats.r_global    = r_global;
    stats.r_detrend   = r_detrend;
end
