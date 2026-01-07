% EngiO - Engineering Optimization framework 
% Copyright C 2022 Institute of Structural Analysis, Leibniz University Hannover and Lucas Dalmer, B.Sc.
%
% This program is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by the Free Software Foundation, either version 3 of the License, or at your option any later version.
% 
% This program is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
% 
% You should have received a copy of the GNU General Public License along with this program. If not, see <https://www.gnu.org/licenses/>.

classdef DividingRectangles < Optimizer
    % DIVIDINGRECTANGLES is a single-objective deterministic algorithm derived from Optimizer.
    %
    % LITERATURE:
    % D. R. Jones, C. D. Perttunen, B. E. Stuckman (1993),
    % Lipschitzian Optimization Without the Lipschitz Constant,
    % Journal of optimization theory and application (Vol. 79, No. 1)

    methods 
        
        function this = DividingRectangles()
            % Function is setting all default parameters

            this.defaultparams = struct('fEpsilon', 10^-4); % Limiter to avoid too local serch (greater = more global serch)

        end

        function initialize(this, nObj, vartype, x_lb, x_ub)
            % Function is initializing all states

            this.states = struct('nDim', numel(x_lb), ... % Dimension of the designspace
                                 'mfCenter', [], ...      % Matrix with centers of Rectangles
                                 'mfLength', [], ...      % Length of Rectangles
                                 'vfDiag', [], ...        % "Radius" of Rectangles
                                 'vfObjectvalues', [], ...% All evaluated objective values
                                 'viPotOptRect', []);     % Set of potentially optimal rectangles
        end

        function samples = generateSamples(this, nObj, vartype, x_lb, x_ub)
            %% Function calculate potentially optimal rectangles and generates the new samples of these
           

            if isempty(this.states.mfCenter)
                % Proof for first iteration and set middlepoint with
                % its dimensions as center, length and sample 
                                                    
                this.states.mfCenter = ones(1, this.states.nDim) .* 0.5;                        % Add middlepoint to centers
                samples = transformNormalizedSamples(this, x_lb, x_ub);                         % Transform the normalized coordinates to serchspace
                this.states.mfLength = ones(1, this.states.nDim);                               % Set the length to 1 (Hypercube)
                vfRectVertex = this.states.mfCenter(1, :) + 0.5 .* this.states.mfLength(1, :);  % Coordinates of right upper vertex
                this.states.vfDiag(1, 1) = norm(this.states.mfCenter(1, :) - vfRectVertex);     % Set max distance from midpoint to vertex ("radius")
                return  % Exit function
                
            end
            
            vfDiagUnique = unique(this.states.vfDiag);  % Vector with unique radius
            this.states.viPotOptRect = [];              % Delete old potentially optimal rectangles

            for iDiag = vfDiagUnique'
                % Loop over the unique radius and add always the rectangle
                % with min objectvalue as pot. opt. rect.

                vfiDiag = ones(length(this.states.vfDiag), 1) .* iDiag;             % Auxillary vector to find the corresponding entries with unique radius
                idx = find(vfiDiag == this.states.vfDiag);                          % Index of entries with the current unique radius
                [~, fmin] = min(this.states.vfObjectvalues(idx));                   % Just take the index where the objective value is minimal
                this.states.viPotOptRect = [this.states.viPotOptRect; idx(fmin)];   % Add this index ( = rectangle) to potentially optimal rectangles

            end

            i = 0;  % Loop variable
            
            % Delete potentially optimal rectangeles if they doesn't satisfy the condition: 
            % f(cj) - K*dj <= fmin - epsilon * |fmin| or they're not on the lower right convex hull
            while i < length(this.states.viPotOptRect)
                % Loop over the potentially optimal rectangles
    
                if i == 0
                    % Anchor a line at (0, fmin - epsilon * |fmin| and
                    % calculate the slope to the pot. opt. rect. (Just in the first Loop)

                    b = min(this.states.vfObjectvalues) - this.params.fEpsilon * abs(min(this.states.vfObjectvalues));  % Constant of function: y = slope * x + b
                    vfSlope = (this.states.vfObjectvalues(this.states.viPotOptRect) - b) ./ this.states.vfDiag(this.states.viPotOptRect);
                
                else
                    % Anchor a line at the current objectvalue of the i-th
                    % pot. opt. rect. an calculate the slope to the next
                    % n-i pot. opt. rect.
                   
                    b = this.states.vfObjectvalues(this.states.viPotOptRect(i));    % Constant of function: y = slope * x + b
                    vfSlope = (this.states.vfObjectvalues(this.states.viPotOptRect(i + 1 : end)) - b) ./ this.states.vfDiag(this.states.viPotOptRect(i + 1 : end));
                
                end

                [min_slope, idx] = min(vfSlope);    % Find the index of minimal slope

                if length(vfSlope) - length(unique(vfSlope)) ~= 0
                    % If there are pot. opt. rect. with the same slope take
                    % these with the largest radius

                    bMinSlope = ones(length(vfSlope), 1) * min_slope == vfSlope;    % Boolean vector with 1 on position of min slope
                    idx = find(bMinSlope, 1, 'last');   % Find the last (largest) pot. opt. rect. with the min slope

                end

                if idx > 1
                    % If the index is bigger then 1 (the followed pot.
                    % opt. rect. doesn't satisfy the condition or is not on
                    % the lower right convex hull -> delete those pot. opt. rect.
                    
                    this.states.viPotOptRect(i + 1 : idx + i - 1) = []; % delete

                end

                i = i + 1;  % rise loop variable
            end

            miId = eye(this.states.nDim);   % Identity Matrix with unit vectors

        % Plot every iteration just to know where the samples are
%             scatter3(this.states.mfCenter(:, 1), this.states.mfCenter(:, 2), [1 : size(this.states.mfCenter, 1)]', "black", "filled", "o");
%             xlim([0, 1]);
%             ylim([0, 1]);
%             hold on;

            
            for iPotOptRect = this.states.viPotOptRect'
                % Calculate the new normalized centerpoints for each
                % potentially optimal rectangle
                  
                [~, idx] = sort(this.states.mfLength(iPotOptRect, :), 'descend'); % Index of descend sorted sidelength

                for i = 1 : this.states.nDim
                    % Loop over the dimensions

                    iLastRow = size(this.states.mfCenter, 1);   % Row of the last rectangle

                    if (i == 1) || (this.states.mfLength(iPotOptRect, idx(i)) == this.states.mfLength(iPotOptRect, idx(1)))
                        % If its the 1st (longes dimension) or the dimension has the same
                        % length as the 1st dimension add the two new centers 

                        this.states.mfCenter(iLastRow + 1, :) = this.states.mfCenter(iPotOptRect, :) + 1/3 .* this.states.mfLength(iPotOptRect, idx(i)) .* miId(idx(i), :);
                        this.states.mfCenter(iLastRow + 2, :) = this.states.mfCenter(iPotOptRect, :) - 1/3 .* this.states.mfLength(iPotOptRect, idx(i)) .* miId(idx(i), :);

                    % Plot every iteration just to know where the samples are
%                         scatter3(this.states.mfCenter(iLastRow + 1 : iLastRow + 2, 1), this.states.mfCenter(iLastRow + 1 : iLastRow + 2, 2), [iLastRow + 1 : iLastRow + 2]', "red", "filled", "o");
%                         view(2);
%                         hold on;

                    end

                end

            end
            
            samples = transformNormalizedSamples(this, x_lb, x_ub);
            % Transform the new normalized centers to samples in serchspace

        end


        function terminate = processResults(this, samples, objectiveValues)
            %% Function divides the potentially optimal rectangles with respect of its objective value

            this.states.vfObjectvalues = [this.states.vfObjectvalues; objectiveValues];  % Add new objective values
            iNewCenters = size(this.states.mfCenter, 1) - size(this.states.mfLength, 1); % Difference in arraylength of Centers & Length
            iRow = 0;                                                                    % Counter to identify witch objective values belongs to each iPotOptRect

            if isempty(this.states.viPotOptRect)
                % Proof if its the first iteration -> Exit function

                terminate = false;
                return

            end

            for iPotOptRect = this.states.viPotOptRect'
                % Divide each potentially optimal rectangle via update the
                % length and "radius"
                
                % Declaration of auxillary variables:
                vfLengthSquare = ones(1, this.states.nDim) .* max(this.states.mfLength(iPotOptRect, :));            % Vector with dimensions (length) if iPotOptRect is a square
                vbLongDim = this.states.mfLength(iPotOptRect, :) == vfLengthSquare;                                 % Boolean vector witch indicates the long dimensions of iPotOptRect
                this.states.mfLength(iPotOptRect, vbLongDim) = this.states.mfLength(iPotOptRect, vbLongDim) .* 1/3; % Update dimensions of the iPotOptRect (the center of each iPotOptRect is after division always a square)
                vfRectVertex = this.states.mfCenter(iPotOptRect, :) + 0.5 .* this.states.mfLength(iPotOptRect, :);  % New coordinates of the right upper vertex
                this.states.vfDiag(iPotOptRect, 1) = round(vecnorm(this.states.mfCenter(iPotOptRect, :) - vfRectVertex), 15);  % New distance to the right upper vertex
                iLongDim = sum(vbLongDim);                                          % Quantity of long dimensions
                iLastLength = size(this.states.mfLength, 1);                        % Indicates the last row with length entries
                [~, idx] = sort(objectiveValues(iRow + 1 : iRow + 2 * iLongDim));   % Indexing of the objective values that belongs to iPotOptRect (lowest first)
                iRow = iRow + 2 * iLongDim;                                         % Update the objective value row counter
                viDimOrder = unique(round(idx ./ 2), 'stable');                     % Vector with the order of dividing the dimensions

                if iLongDim ~= this.states.nDim
                    % If there is a dimension not long set the length in
                    % this direction as the same as befor (no dividing in
                    % short dimensions) & update the entries of viDimOrder
                    iDim = 1;
                    for i = 1 : length(vbLongDim)
                        if vbLongDim(i) == 1
                            viDimOrder(iDim) = i;
                            iDim = iDim + 1;
                        elseif vbLongDim(i) == 0
                            this.states.mfLength(iLastLength + 1 : iLastLength + 2 * iLongDim, i) = this.states.mfLength(iPotOptRect, 1);
                        end
                    end
                end

                viDimOrderSort = sort(viDimOrder);  % Sorted order of dimensions

                for i = 1 : iLongDim
                    % Loop over the centers in each long dimensions. Is needed to find the
                    % correct row for length entries 

                    % Auxillary variables to proof if current row of
                    % demension (center) is equal to the column of dimension (length)
                    bSame = false;
                    iDim = viDimOrderSort(i);
                
                    for iDimOrder = viDimOrder'
                        % Loop over the dimensions (length) in order of dividing
    
                            if bSame == false
                                % Until the dimension (length) is equal to
                                % the dimension (center) divide the length
    
                                this.states.mfLength(iLastLength + i * 2 - 1 : iLastLength + i * 2, iDimOrder) = this.states.mfLength(iPotOptRect, 1);
    
                            elseif bSame == true
                                % If the demensions (length, center) were
                                % already the same don't divide the length anymore
    
                                this.states.mfLength(iLastLength + i * 2 - 1 : iLastLength + i * 2, iDimOrder) = this.states.mfLength(iPotOptRect, 1) * 3;
    
                            end
    
                        if iDimOrder == iDim
                            % If the dimension (length) is equal to the
                            % dimension (center) change the bool 

                            bSame = true;

                        end

                    end

                end

            end

            % Update the last row of length entries & add the radius
            iLastLength = size(this.states.mfLength, 1);
            mfRectVertex = this.states.mfCenter(iLastLength - iNewCenters + 1 : iLastLength, :) + 0.5 .* this.states.mfLength(iLastLength - iNewCenters + 1 : iLastLength, :);
            this.states.vfDiag(iLastLength - iNewCenters + 1 : iLastLength, 1) = round(vecnorm(mfRectVertex - this.states.mfCenter(iLastLength - iNewCenters + 1 : iLastLength, :), 2, 2), 15);
            terminate = false;

        end

    end

    methods(Access = private)
        %% Private methods called by DividingRectangles

        function Samples = transformNormalizedSamples(this, x_lb, x_ub)
            % This function is doing the back transformation from
            % mormalized centers -> to samples in serchspace
            
            iLastLength = size(this.states.mfLength, 1);
            mfNewCenters = this.states.mfCenter(iLastLength + 1 : end, :);
            Samples = mfNewCenters .* (x_ub - x_lb) + x_lb;

        end

    end

end