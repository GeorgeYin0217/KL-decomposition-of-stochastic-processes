function plotCov_Convergence_KLE(verification_data)
% PLOTCONVERGENCE 在同一张图上绘制 verification_data 中任意多个变量的收敛曲线
%   Input:
%     verification_data - struct containing convergence.sample_convergence

    sc = verification_data.convergence.sample_convergence;
    sample_sizes = sc.sample_sizes;    % x-axis: sample sizes

    % find all variable fields (exclude sample_sizes)
    vars = fieldnames(sc);
    vars(strcmp(vars,'sample_sizes')) = [];

    % reference lines for correlations
    ref_vals   = [0.9, 0.95];
    ref_colors = {'r','b'};

    % marker styles
    markers = {'-o','-s','-d','-^','-v','-<','->','-p','-h'};

    %% Plot 1: convergence coefficients
    figure;
    hold on;
    for i = 1:numel(vars)
        varname = vars{i};
        y = sc.(varname).correlations;
        style = markers{ mod(i-1, numel(markers)) + 1 };
        plot(sample_sizes, y, style, 'LineWidth', 1.5);
    end
    % reference lines
    for k = 1:numel(ref_vals)
        yline(ref_vals(k), '--', 'Color', ref_colors{k}, 'LineWidth', 1.2);
    end
    xlabel('Sample Size', 'Interpreter', 'none');
    ylabel('Convergence Coefficient', 'Interpreter', 'none');
    title('Convergence Comparison', 'Interpreter', 'none');
    legend_entries = [vars; {'90%'; '95%'}];
    legend(legend_entries, 'Location', 'best', 'Interpreter', 'none');
    grid on;
    hold off;

    %% Plot 2: relative RMSE
    figure;
    hold on;
    for i = 1:numel(vars)
        varname = vars{i};
        y = sc.(varname).relative_rmse;
        style = markers{ mod(i-1, numel(markers)) + 1 };
        plot(sample_sizes, y, style, 'LineWidth', 1.5);
    end
    xlabel('Sample Size', 'Interpreter', 'none');
    ylabel('Relative RMSE', 'Interpreter', 'none');
    title('Relative RMSE Comparison', 'Interpreter', 'none');
    legend(vars, 'Location', 'best', 'Interpreter', 'none');
    grid on;
    hold off;
end
