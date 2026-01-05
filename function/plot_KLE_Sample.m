function pj_error = plot_KLE_Sample(var_idx, sample_idx, grid_res, X_t_samples, eigen_data, Cov, Mu, unique_coords, coordinates, adjust_elems)
% PLOT_KLE_SAMPLE  通用 Karhunen–Loève 模拟结果绘图函数
%
% [pj_error] = plot_KLE_Sample(...)
% Returns:
%   pj_error   – a #steps×2 matrix, first column is p_j, second column is
%                abs(mean(ε_KL)) at that truncation

    % 1) Simulated field distribution
    figure;
    X_var = squeeze(X_t_samples(var_idx, :, :)); % num_samples×n
    sample_vals = X_var(sample_idx, :);
    plot_Interpolated_Sample_2D(sample_vals, unique_coords, coordinates, adjust_elems, grid_res);
    title(sprintf('Variable %d, Sample %d: Simulated Distribution', var_idx, sample_idx));
    xlabel('X coordinate');
    ylabel('Y coordinate');

    % 2) KL truncation error distribution (full p_j)
    eigs_j = eigen_data{var_idx,1};   % p_j×1
    V_j    = eigen_data{var_idx,2};   % n×p_j
    R_j    = Cov{var_idx, var_idx};   % n×n
    [epsilon_KL, var_XM] = compute_discretization_error_2D(eigs_j, V_j, R_j);

    figure;
    plot_Interpolated_Sample_2D(abs(epsilon_KL'), unique_coords, coordinates, adjust_elems, grid_res);
    title(sprintf('Variable %d, Sample %d: KL Truncation Error', var_idx, sample_idx));
    xlabel('X coordinate');
    ylabel('Y coordinate');

    % 3) Probability distribution
    probMat = voronoi_probabilities_multi(X_var, Mu{var_idx}, sqrt(var_XM));  % num_samples×n
    figure;
    plot_Interpolated_Sample_2D(probMat(sample_idx, :), unique_coords, coordinates, adjust_elems, grid_res);
    title(sprintf('Variable %d, Sample %d: Probability Distribution', var_idx, sample_idx));
    xlabel('X coordinate');
    ylabel('Y coordinate');

    % 4) Mean KL error vs. number of eigenvalues p_j (log–log), and output
    p_max     = numel(eigs_j);
    fractions = linspace(0.05, 0.99, 20);   % 从 0.05 到 0.99 共 20 步
    p_vec     = unique(round(fractions * p_max));  % 对应的 p_j 值，去重并四舍五入

    mean_error = zeros(size(p_vec));
    for k = 1:numel(p_vec)
        p = p_vec(k);
        eigs_sub = eigs_j(1:p);
        V_sub    = V_j(:,1:p);
        epsilon  = compute_discretization_error_2D(eigs_sub, V_sub, R_j);
        mean_error(k) = abs(mean(epsilon));      % use abs(mean(...))
    end

    % assemble output: [p_j, abs(mean(epsilon_KL))]
    pj_error = [p_vec(:), mean_error(:)];

    % plot only once in log–log
    figure;
    loglog(pj_error(:,1), pj_error(:,2), '-o', 'LineWidth', 1.5);
    xlabel('Number of eigenvalues p_j');
    ylabel('abs(mean discretization error \epsilon_{KL})');
    title(sprintf('Variable %d: Mean KL Error vs p_j (log–log)', var_idx));
    grid on;
end
