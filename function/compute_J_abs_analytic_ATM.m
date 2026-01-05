function Jdet = compute_J_abs_analytic_ATM(points, t, w1)
% JACOBIAN_DET_LAGRANGIAN
% 计算线性拉格朗日流映射在各时间点的雅可比矩阵行列式，并按每个空间点复制成 n×m 矩阵
%
% 【背景与结论】
% 线性速度场 v(x) = A (x - x_c)，其中
%   A = [-w1,  w2; -w2, -w1]
% 的精确流映射为 x(t) = x_c + expm(t*A) (x(0)-x_c)。
% 其雅可比矩阵为 **J**_Φ(t) = expm(t*A)，因此
%   det(**J**_Φ(t)) = exp(tr(A)*t) = exp(-2*w1 * t)。
% 注意：该行列式与空间位置无关（与 w2 也无关），
%       若进一步与漩涡各向异性（面积保持，det=1）复合，整体行列式不变。
%
% 输入：
%   points : n×2 空间点坐标（仅用于确定 n，用不到具体坐标值）
%   t      : m×1 或 1×m 时间向量
%   w1     : 收敛（各向同性缩放）参数
%
% 输出：
%   Jdet   : n×m 矩阵，第 j 列为 det(**J**_Φ(t_j)) 在所有 n 个点处的取值（数值相同）
%
% 用法示例：
%   n = 5; points = rand(n,2); t = linspace(0,3,4);
%   w1 = 0.2;
%   Jdet = jacobian_det_lagrangian(points, t, w1);

    % ---- 输入检查 ----
    if size(points,2) ~= 2
        error('points 必须为 n×2 矩阵。');
    end
    if ~isvector(t)
        error('t 必须为向量。');
    end
    if ~isscalar(w1)
        error('w1 必须为标量。');
    end

    % ---- 规格化形状 ----
    n = size(points,1);
    t = t(:).';             % 转为 1×m 行向量

    % ---- 行列式（与空间位置无关）----
    det_t = exp(-2*w1 .* t);   % 1×m

    % ---- 复制成 n×m 输出矩阵 ----
    Jdet = ones(n,1) * det_t;  % n×m
end
