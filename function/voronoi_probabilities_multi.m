function [probabilityMatrix, KS_w, KS_uw, KS_parts] = voronoi_probabilities_multi(X_t_samples, mu, sigma, doPlot, jplot, showUnweighted)
% VORONOI_PROBABILITIES_MULTI
% ---------------------------------------------------------------
% 计算 n×m 高斯随机样本矩阵每列的 Voronoi-剖分区间概率；
% 同时计算相对理论正态CDF的一样本 KS 距离（加权与无权对照），
% 并按原有绘图风格在图上叠加 KS 距离的竖线与数值标注。
%
% 输入
%   X_t_samples : (n×m) 高斯随机样本矩阵
%   mu          : (m×1) 或 (1×m) 均值
%   sigma       : (m×1) 或 (1×m) 标准差（正）
%   doPlot      : (可选, logical) 是否绘图，默认 true
%   jplot       : (可选, scalar) 指定绘制列，默认 1
%   showUnweighted : (可选, logical) 是否在图上叠加无权ECDF，默认 false
%
% 输出
%   probabilityMatrix : (n×m) 每列区间概率（与 X_t_samples 同序）
%   KS_w              : (1×m) 加权 KS 距离（Voronoi 加权 ECDF vs 理论 CDF）
%   KS_uw             : (1×m) 无权 KS 距离（ECDF vs 理论 CDF，对照）
%   KS_parts          : 结构体，含 D^+/D^- 的细分（加权与无权）
% ---------------------------------------------------------------

%% 0) 可选参数与基本检查
if nargin < 4 || isempty(doPlot),        doPlot = true;          end
if nargin < 5 || isempty(jplot),         jplot = 1;              end
if nargin < 6 || isempty(showUnweighted),showUnweighted = false; end

[n, m] = size(X_t_samples);
mu    = mu(:).';      % 强制行向量
sigma = sigma(:).';
if numel(mu) ~= m || numel(sigma) ~= m
    error('mu、sigma 的长度必须与 X_t_samples 列数一致');
end
if any(sigma <= 0)
    error('sigma 中存在非正数');
end
if jplot < 1 || jplot > m
    error('jplot 超出列范围。');
end

%% 1) 排序与 Voronoi 区间（按列独立）
[sortedVals, sortIdx] = sort(X_t_samples, 1);          % n×m
midPts     = (sortedVals(1:end-1,:) + sortedVals(2:end,:)) ./ 2;
intervals  = [-inf(1,m); midPts; inf(1,m)];            % (n+1)×m
leftBnd    = intervals(1:end-1,:);
rightBnd   = intervals(2:end  ,:);

%% 2) 构造与样本同形的 mu、sigma
muMat    = repmat(mu   , n, 1);     % n×m
sigmaMat = repmat(sigma, n, 1);     % n×m

%% 3) 计算排序后区间概率（Voronoi 权重，排序序）
probsSorted = normcdf(rightBnd, muMat, sigmaMat) - ...
              normcdf(leftBnd , muMat, sigmaMat);   % n×m

%% 4) 恢复到原样本顺序
probabilityMatrix           = zeros(n, m);
linIdx                      = sortIdx + (0:m-1).*n;
probabilityMatrix(linIdx)   = probsSorted;

%% 5) 计算每列 KS（加权与无权）
KS_w       = zeros(1,m);   % 加权 KS
KS_uw      = zeros(1,m);   % 无权 KS
Dplus_w    = zeros(1,m);
Dminus_w   = zeros(1,m);
Dplus_uw   = zeros(1,m);
Dminus_uw  = zeros(1,m);

for j = 1:m
    xs = sortedVals(:,j);          % 升序样本
    ws = probsSorted(:,j);         % 对应权重（应和为1）
    s  = sum(ws);
    if s <= 0
        error('第 %d 列 Voronoi 权重和为非正，请检查数据。', j);
    end
    ws = ws / s;                   % 数值稳健：强制归一

    % —— 加权经验CDF（右连续）及其左极限 ——
    Fw      = cumsum(ws);
    Fw_left = [0; Fw(1:end-1)];

    % —— 理论CDF（正态） ——
    Fth = normcdf(xs, mu(j), sigma(j));

    % —— KS 的三项（加权） ——
    Dplus_w(j)  = max(Fw - Fth);
    Dminus_w(j) = max(Fth - Fw_left);
    KS_w(j)     = max(Dplus_w(j), Dminus_w(j));

    % —— 无权ECDF（对照） ——
    wunif    = (1/n) * ones(n,1);
    Fun      = cumsum(wunif);          % 右连续
    Fun_left = [0; Fun(1:end-1)];
    Dplus_uw(j)  = max(Fun - Fth);
    Dminus_uw(j) = max(Fth - Fun_left);
    KS_uw(j)     = max(Dplus_uw(j), Dminus_uw(j));
end

KS_parts = struct('Dplus_w', Dplus_w, 'Dminus_w', Dminus_w, ...
                  'Dplus_uw', Dplus_uw, 'Dminus_uw', Dminus_uw);

%% ===== 绘图区域（可直接粘贴到你的函数末尾绘图位置）=====
% 依赖变量（需已存在）：sortedVals, probsSorted, mu, sigma
% 可选变量：jplot（要绘制的列，默认1）

if ~exist('jplot','var') || isempty(jplot)
    jplot = 1;  % 默认绘制第1列
end

% ---------- 取出该列数据并构造"样本累计概率"（加权ECDF） ----------
xs = sortedVals(:, jplot);                    % 升序样本 x_(1:n)
ws = probsSorted(:, jplot);                   % 对应的Voronoi区间概率（排序序）
ws = ws / sum(ws);                            % 数值稳健：归一化
cumProbCol = cumsum(ws);                      % 加权ECDF（右连续）

% 理论CDF曲线（用于平滑绘制）
xplot   = linspace(min(xs), max(xs), 400);
FthLine = normcdf(xplot, mu(jplot), sigma(jplot));

% ---------- 寻找KS距离达到上确界的位置（加权） ----------
Fth_at_xs = normcdf(xs, mu(jplot), sigma(jplot));  % 理论CDF在各样本点的值
Fw        = cumProbCol;                            % F_w(xs_k)（右连续）
Fw_left   = [0; Fw(1:end-1)];                      % F_w(xs_k^-)（左极限）

deltaR_w  = Fw      - Fth_at_xs;                   % 右侧差
deltaL_w  = Fw_left - Fth_at_xs;                   % 左侧差
absmax_w  = max(abs(deltaR_w), abs(deltaL_w));     % 每个节点处的最大绝对差
[~, iw]   = max(absmax_w);                         % 上确界位置索引

% 选择用于箭头两端的经验CDF端点（右or左，取绝对差更大的一侧）
if abs(deltaR_w(iw)) >= abs(deltaL_w(iw))
    Fw_draw = Fw(iw);          % 经验端点（右）
else
    Fw_draw = Fw_left(iw);     % 经验端点（左）
end
y_th_w = Fth_at_xs(iw);        % 理论端点
x_w    = xs(iw);               % 该样本位置
KS_w_local = abs(Fw_draw - y_th_w);   % 该列的KS距离（本地计算）
% 若主流程已计算 KS_w(jplot)，下面优先显示主流程的数值，否则用 KS_w_local
if exist('KS_w','var') && numel(KS_w) >= jplot && ~isnan(KS_w(jplot))
    KS_label_val = KS_w(jplot);
else
    KS_label_val = KS_w_local;
end

% 箭头"指向点"：用两端中点，视觉上更清晰
x_tip = x_w;
y_tip = (y_th_w + Fw_draw)/2;

% 箭头起点：从右上角往左下"拉"一段
dx = 0.10 * (max(xs) - min(xs));     % 水平偏移（可调）
dy = 0.08 * (1 - 0);                  % 垂直偏移（CDF范围约[0,1]，用绝对量更直观）
x_start = x_tip + dx;
y_start = min(0.98, y_tip + dy);      % 避免文字顶到边界

% ---------- 按你的原风格绘制两条曲线 ----------
fig = figure('Color','w');
ax  = axes('Parent', fig);

plot(ax, xs, cumProbCol, 'LineWidth', 2); hold(ax, 'on');     % 蓝色：样本累积概率
plot(ax, xplot, FthLine, 'r--', 'LineWidth', 2);              % 红色虚线：理论CDF
grid(ax, 'on'); box(ax, 'on');
xlabel(ax, 'Sorted Samples (column 1)');                      % 英文标签
ylabel(ax, 'Cumulative Probability');
title(ax, 'Column-1: Cumulative Probability  vs.  Normal CDF');
legend(ax, {'Weighted samples','Theoretical CDF'}, 'Location','best');

% ---------- 在图上添加"文字箭头"，水平文本 ----------
% 将数据坐标转换为 figure 归一化坐标（annotation 需要 [0,1]）
[xn1, yn1] = data2norm(ax, x_start, y_start);
[xn2, yn2] = data2norm(ax, x_tip,   y_tip);

txt_str = sprintf('KS_w = %.4f at x = %.3g', KS_label_val, x_w);
a = annotation(fig, 'textarrow', [xn1 xn2], [yn1 yn2], ...
    'String', txt_str, ...
    'Color','k', 'LineWidth', 1.8, ...
    'FontSize', 10, 'Interpreter','none');
% 强制水平文字、左对齐（不同版本可能已默认水平）
try
    a.TextRotation = 0;
    a.HorizontalAlignment = 'left';
catch
end

hold(ax, 'off');

%% =======（放在同一 .m 文件末尾的本地子函数）=======
function [xn, yn] = data2norm(ax, xd, yd)
% DATA2NORM: 将轴上的"数据坐标"(xd,yd) 转为 figure 的"归一化坐标"(xn,yn)
% 方便 annotation('textarrow', ...) 使用。
% 说明：未特别处理对数坐标轴；若使用对数轴，请先在数据域转化后再调用本函数。
    axpos = get(ax, 'Position');   % [left bottom width height], 归一化坐标
    xl = xlim(ax); yl = ylim(ax);
    xr = (xd - xl(1)) / max(eps, (xl(2)-xl(1)));
    yr = (yd - yl(1)) / max(eps, (yl(2)-yl(1)));
    xn = axpos(1) + xr * axpos(3);
    yn = axpos(2) + yr * axpos(4);
end


end
