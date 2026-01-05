function X_t_samples = KLE_T_1V_nonstationary(num, num_samples, N_eig_1, f_s)

% 参数设置和预定义 (与之前版本相同)
freq_psd = linspace(-f_s/2, f_s/2, num);
omega_psd = 2 * pi * freq_psd;
df = abs(freq_psd(1) - freq_psd(2));
domega = 2 * pi * df;
t_max = num / f_s;
t = linspace(0, t_max, num);
dt = abs(t(1) - t(2));

% 获取功率谱密度和调制函数
[S_omega, a_non, ~] = getPSD_1D(2);

% 计算自相关函数 (不需要绘图)
[R_t_v, ~, ~, ~] = compute_psd(S_omega, num, f_s, false);

% 计算非平稳自相关矩阵 (与之前版本相同)
R_m_s = toeplitz(real(R_t_v));
syms t_a;
a_non_vec = double(subs(a_non, t_a, t));
row_factors = a_non_vec.';
col_factors = a_non_vec;
R_m = R_m_s .* (row_factors * col_factors);

% 使用Galerkin方法和三角基函数
Theta_s = trig_basis_matrix(t, t(1), t(end), N_eig_1);
A_ij = dt * dt * (Theta_s' * R_m * Theta_s);
[F, D_1] = eig(A_ij);
V_1 = Theta_s * F;


% 处理特征值和特征向量 (与之前版本相同)
eigs_1 = diag(D_1);
positive_idx = find(eigs_1 > 0);
N_eigs = length(positive_idx);
eigs_p = eigs_1(positive_idx(1:N_eigs));
V_p = V_1(:, positive_idx(1:N_eigs));
[eigs1, idx] = sort(eigs_p, 'descend');
V1 = V_p(:, idx);

% KL展开 (与之前版本相同)
s_kl = length(eigs1);
lambda_1 = diag(sqrt(eigs1));
X_t_samples = zeros(num_samples, length(V1));
xi = randn(num_samples, s_kl);

for i = 1:num_samples
    xi_1 = xi(i, :);
    X_1 = xi_1 * lambda_1 * V1.';
    X_t_samples(i, :) = X_1;
end

end


%  辅助函数 trig_basis_matrix (保持不变)
function Psi = trig_basis_matrix(t, a, b, N)
    L = b - a;
    M = length(t);
    Psi = zeros(M, N);
    for k = 0:N-1
        if k == 0
            Psi(:, k+1) = ones(M, 1) / sqrt(L);
        elseif mod(k, 2) == 1
            i = (k + 1)/2;
            freq = 2 * pi * i / L;
            Psi(:, k+1) = sqrt(2/L) * cos(freq * (t - a));
        else
            i = k/2;
            freq = 2 * pi * i / L;
            Psi(:, k+1) = sqrt(2/L) * sin(freq * (t - a));
        end
    end
end

