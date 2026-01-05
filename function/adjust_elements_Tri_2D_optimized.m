function [singularEdge, adjust_elems] = adjust_elements_Tri_2D_optimized(elements)
% assignSingularEdges: 为给定的三角形网格分配“奇异边”，并返回新的连通性 adjust_elems
% 
% 输入:
%   elements: 3×N 的整数矩阵，每列是一张三角形单元的三个顶点编号
%
% 输出:
%   singularEdge: 1×N 的向量，singularEdge(t) = 1/2/3 表示第 t 个单元选哪条本地边为奇异边
%   adjust_elems: 3×N 的整数矩阵，为了保证奇异边对应的两个顶点都放在该列的最后两行，
%                 对每个单元顶点编号做了循环位移。
%
% 说明:
%   1) 每个三角形恰好有一条奇异边。
%   2) 如果一条边是奇异边，则与它相邻的两个三角形在该边上都标记为奇异边。
%   3) 返回的 adjust_elems 中，每列的最后两行 (row2, row3) 就是该三角形的奇异边顶点。
% 优化版本的奇异边分配算法
%
% 主要优化:
% 1. 使用数值键替代字符串键提高效率
% 2. 预分配内存减少动态分配
% 3. 简化邻接关系存储结构
% 4. 优化一致性检查逻辑
% 5. 添加边界情况处理

    N = size(elements, 2);
    singularEdge = zeros(1, N);
    
    % 获取最大顶点编号用于构造数值键
    max_vertex = max(elements(:));
    
    %% 1. 优化的边映射构建 - 使用数值键
    edgeToTriangles = containers.Map('KeyType','int64','ValueType','any');
    
    for t = 1:N
        v = elements(:, t);
        edges = [sort([v(1), v(2)]); sort([v(2), v(3)]); sort([v(3), v(1)])];
        
        for eIdx = 1:3
            edge = edges(eIdx, :);
            key = int64(edge(1)) * int64(max_vertex + 1) + int64(edge(2));
            
            if ~isKey(edgeToTriangles, key)
                edgeToTriangles(key) = [t, eIdx];
            else
                edgeToTriangles(key) = [edgeToTriangles(key); t, eIdx];
            end
        end
    end
    
    %% 2. 优化的邻接关系构建 - 使用矩阵存储
    % neighborMatrix(i,j) 存储三角形i在本地边j上的邻居信息
    % 值为邻居三角形编号，0表示边界边
    neighborMatrix = zeros(N, 3);
    sharedEdgeMatrix = zeros(N, 3); % 存储对应的邻居本地边编号
    
    allKeys = cell2mat(edgeToTriangles.keys);
    for i = 1:length(allKeys)
        data = edgeToTriangles(allKeys(i));
        if size(data, 1) == 2
            t1 = data(1,1); e1 = data(1,2);
            t2 = data(2,1); e2 = data(2,2);
            
            neighborMatrix(t1, e1) = t2;
            sharedEdgeMatrix(t1, e1) = e2;
            neighborMatrix(t2, e2) = t1;
            sharedEdgeMatrix(t2, e2) = e1;
        end
    end
    
    %% 3. 优化的回溯算法
    function ok = assignEdgeToTriangle(t)
        if t > N
            ok = true;
            return;
        end
        
        if singularEdge(t) ~= 0
            ok = assignEdgeToTriangle(t + 1);
            return;
        end
        
        % 检查是否有强制约束
        forced_edge = checkForcedConstraints(t);
        if forced_edge > 0
            candidates = forced_edge;
        else
            candidates = 1:3;
        end
        
        for candidateE = candidates
            if canAssignOptimized(t, candidateE)
                % 记录旧状态用于回退
                [changed_triangles, old_values] = applyAssignment(t, candidateE);
                
                ok = assignEdgeToTriangle(t + 1);
                if ok
                    return;
                end
                
                % 回退
                rollbackAssignment(changed_triangles, old_values);
            end
        end
        
        ok = false;
    end
    
    function forced_edge = checkForcedConstraints(tri)
        % 检查是否有邻居已经强制要求某条边为奇异边
        forced_edge = 0;
        for e = 1:3
            neighbor_tri = neighborMatrix(tri, e);
            if neighbor_tri > 0
                neighbor_edge = sharedEdgeMatrix(tri, e);
                if singularEdge(neighbor_tri) == neighbor_edge
                    if forced_edge == 0
                        forced_edge = e;
                    elseif forced_edge ~= e
                        % 冲突：多个邻居要求不同的边
                        forced_edge = -1;
                        return;
                    end
                end
            end
        end
    end
    
    function tf = canAssignOptimized(tri, e)
        % 优化的一致性检查
        neighbor_tri = neighborMatrix(tri, e);
        if neighbor_tri > 0
            neighbor_edge = sharedEdgeMatrix(tri, e);
            if singularEdge(neighbor_tri) ~= 0 && singularEdge(neighbor_tri) ~= neighbor_edge
                tf = false;
                return;
            end
        end
        
        % 检查其他边的约束
        for other_e = 1:3
            if other_e == e
                continue;
            end
            other_neighbor = neighborMatrix(tri, other_e);
            if other_neighbor > 0
                other_neighbor_edge = sharedEdgeMatrix(tri, other_e);
                if singularEdge(other_neighbor) == other_neighbor_edge
                    tf = false;
                    return;
                end
            end
        end
        
        tf = true;
    end
    
    function [changed_triangles, old_values] = applyAssignment(tri, e)
        changed_triangles = tri;
        old_values = singularEdge(tri);
        singularEdge(tri) = e;
        
        % 传播到邻居
        neighbor_tri = neighborMatrix(tri, e);
        if neighbor_tri > 0
            neighbor_edge = sharedEdgeMatrix(tri, e);
            if singularEdge(neighbor_tri) == 0
                changed_triangles = [changed_triangles, neighbor_tri];
                old_values = [old_values, 0];
                singularEdge(neighbor_tri) = neighbor_edge;
            end
        end
    end
    
    function rollbackAssignment(changed_triangles, old_values)
        for i = 1:length(changed_triangles)
            singularEdge(changed_triangles(i)) = old_values(i);
        end
    end
    
    % 开始分配
    ok = assignEdgeToTriangle(1);
    if ~ok
        warning('No consistent singular-edge assignment found for this mesh.');
        % 提供备选方案：贪心分配
        singularEdge = greedyAssignment();
    end
    
    %% 4. 贪心备选算法
    function greedy_result = greedyAssignment()
        greedy_result = zeros(1, N);
        visited = false(1, N);
        
        for start_tri = 1:N
            if visited(start_tri)
                continue;
            end
            
            % BFS分配连通分量
            queue = start_tri;
            while ~isempty(queue)
                current = queue(1);
                queue(1) = [];
                
                if visited(current)
                    continue;
                end
                visited(current) = true;
                
                if greedy_result(current) == 0
                    % 选择第一个可行的边
                    for e = 1:3
                        if canAssignGreedy(current, e, greedy_result)
                            greedy_result(current) = e;
                            
                            % 传播到邻居
                            neighbor = neighborMatrix(current, e);
                            if neighbor > 0
                                neighbor_edge = sharedEdgeMatrix(current, e);
                                greedy_result(neighbor) = neighbor_edge;
                                if ~visited(neighbor)
                                    queue(end+1) = neighbor;
                                end
                            end
                            break;
                        end
                    end
                end
                
                % 添加未访问的邻居到队列
                for e = 1:3
                    neighbor = neighborMatrix(current, e);
                    if neighbor > 0 && ~visited(neighbor)
                        queue(end+1) = neighbor;
                    end
                end
            end
        end
    end
    
    function tf = canAssignGreedy(tri, e, current_assignment)
        neighbor = neighborMatrix(tri, e);
        if neighbor > 0
            neighbor_edge = sharedEdgeMatrix(tri, e);
            if current_assignment(neighbor) ~= 0 && current_assignment(neighbor) ~= neighbor_edge
                tf = false;
                return;
            end
        end
        tf = true;
    end
    
    %% 5. 构造调整后的单元矩阵（保持原逻辑）
    adjust_elems = zeros(3, N);
    for t = 1:N
        v = elements(:, t);
        e = singularEdge(t);
        
        switch e
            case 1
                adjust_elems(:, t) = [v(3); v(1); v(2)];
            case 2
                adjust_elems(:, t) = [v(1); v(2); v(3)];
            case 3
                adjust_elems(:, t) = [v(2); v(3); v(1)];
            otherwise
                adjust_elems(:, t) = v;
        end
    end
end