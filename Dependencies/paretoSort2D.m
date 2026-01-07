function idxPareto = paretoSort2D(objs)
% Fast Pareto sort for 2D minimization
% Input:  objs - [n x 2] matrix with two objectives to minimize
% Output: idxPareto - indices of Pareto-optimal points

    % Step 1: Sort by first objective
    [~, sortIdx] = sort(objs(:,1), 'ascend');
    sortedObjs = objs(sortIdx, :);

    % Step 2: Linear scan to find non-dominated points
    paretoMask = false(size(objs,1),1);
    minObj2 = inf;

    for i = 1:size(objs,1)
        if sortedObjs(i,2) < minObj2
            paretoMask(i) = true;
            minObj2 = sortedObjs(i,2);
        end
    end

    % Step 3: Return original indices of Pareto points
    idxPareto = sortIdx(paretoMask);
end