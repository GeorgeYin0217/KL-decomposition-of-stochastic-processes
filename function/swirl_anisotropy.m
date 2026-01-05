function P_swirl = swirl_anisotropy(P, omega, kappa, center_xy)
% SWIRL_ANISOTROPY 漩涡各向异性坐标变换（半径相关的旋转角）
% -------------------------------------------------------------------------
% 公式：
%   r   = ||x - x_c||
%   θ(r)= omega * exp( - (r/kappa)^2 )
%   x~  = x_c + R(θ(r)) * (x - x_c)
% 其中 R(θ) 为 2D 旋转矩阵。
%
% 输入：
%   P           : n×2，原始点坐标
%   omega       : 标量，总旋转角权重
%   kappa       : 标量，衰减尺度（控制漩涡作用范围）
%   center_xy   : 1×2 或 2×1，中心 (x0, y0)
%
% 输出：
%   P_swirl     : n×2，施加漩涡各向异性后的新坐标
% -------------------------------------------------------------------------

x0 = center_xy(1); y0 = center_xy(2);
U  = P - [x0, y0];                    % n×2，去中心
r  = sqrt(sum(U.^2, 2));              % n×1，半径
theta = omega .* exp( - (r./kappa).^2 );  % n×1，角度

ct = cos(theta);  st = sin(theta);    % n×1

% 对每个点做 R(θ) * u：
% [x'] = [ cosθ  -sinθ ] [u_x]
% [y']   [ sinθ   cosθ ] [u_y]
x_rot =  ct .* U(:,1) - st .* U(:,2);
y_rot =  st .* U(:,1) + ct .* U(:,2);

P_swirl = [x_rot + x0, y_rot + y0];
end
