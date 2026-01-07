% EngiO - Engineering Optimization framework 
% Copyright C 2020 Institute of Structural Analysis, Leibniz University Hannover 
%
% This program is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by the Free Software Foundation, either version 3 of the License, or at your option any later version.
% 
% This program is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
% 
% You should have received a copy of the GNU General Public License along with this program. If not, see <https://www.gnu.org/licenses/>. 

% NSGA-II
% AUTHOR: Ricarda Berger

% xxx
% Derived from BASE CLASS Optimizer
%
% LITERATURE:
% - Deb, K.; Agrawal, S.; Pratap, A. and Meyarivan, T. (xxxx): A Fast 
% Elitist Non-Dominated Sorting Genetic Algorithm for Multi-Objective 
% Optimization: NSGA-II, KanGAL Report No. 200001
%
% AUTHOR:
% Ricarda Berger (r.berger@isd.uni-hannover.de)
% Institute of Structural Analysis
% Leibniz Universität Hannover
%
% RELEASE INFORMATION:
% Initially released: 2018-10-09 (rbe)
% Last updated:       2018-10-09 (rbe)

classdef NSGA2 < Optimizer
    methods
        %------------------------------------------------------------------
        % NSGA2
        %------------------------------------------------------------------
        function this = NSGA2()
            
            this.defaultparams = struct('crossPercentage', 0.9,...         % Crossover percentage
                                      'crossRange', 0.4,...              % Crossover range factor
                                      'mutationPercentage', 0.5,...     % Mutation percentage
                                      'mutationRange', 0.2,...           % Mutation range factor
                                      'popSize', 500 ...                 % Population size
                                     );
            
                 
        end
        %------------------------------------------------------------------
        % INITIALIZE
        %------------------------------------------------------------------
        function initialize(this, nObj, vartype, x_lb, x_ub)
            
            % Check for popsize
            if ( mod(this.params.popSize, 2) ~= 0 )
                error('Population of %d is not even!', this.params.popSize);
            end
            
            % Initialize all states
            this.states = struct('f', inf(this.params.popSize, nObj),...                                    % Objective function values for current samples
                'f_g', inf(this.params.popSize, nObj),...                                                 % Objective function values for global best sample
                'f_temp', inf(this.params.popSize, nObj),...                                                                  % Current generation
                'x', zeros(this.params.popSize, length(x_lb)),...                                         % Current samples
                'x_c', zeros(floor(this.params.popSize*this.params.crossPercentage), length(x_lb)),...    % Crossover samples
                'x_g', inf(this.params.popSize, length(x_lb)),...                                         % Global best sample
                'x_m', zeros(this.params.popSize-ceil(this.params.popSize*this.params.crossPercentage), length(x_lb)),... % Mutated samples
                'x_temp', zeros(this.params.popSize, length(x_lb)), ...                                   % Samples from last iteration loop 
                'initialized', false);                                      
            
            % Initialize particle positions
            for j = 1:this.params.popSize
                if isempty(vartype)
                    this.states.x(j,:) = x_lb+(x_ub-x_lb).*rand(size(this.states.x(j,:)));
                else
                    for m = 1:length(x_lb)
                        if strcmpi(vartype{m}, 'real')
                            this.states.x(j, m) = x_lb(m)+(x_ub(m)-x_lb(m)).*rand(1);
                        elseif strcmpi(vartype{m}, 'int')
                            this.states.x(j, m) = randi([x_lb(m) x_ub(m)]);
                        end
                    end
                end
            end
            
        end
        %------------------------------------------------------------------
        % GENERATE SAMPLES
        %------------------------------------------------------------------
        function samples = generateSamples(this, nObj, vartype, x_lb, x_ub)
            % Increment loop counter
            if ~this.states.initialized
                samples = this.states.x;
                return
            end
            
            % Allocate states 
            this.states.x_temp = this.states.x; % copy processed samples 
            this.states.f_temp = this.states.f;
            this.states.x_c = [];
            this.states.x_m = [];
            
            paretoFront = this.paretoSort(this.states.f);
            cFront = CrowDistSort(this, nObj,{paretoFront}, numel(paretoFront), 1);
                        
            % Loop over crossover particles
            for j = 1:floor(this.params.popSize*this.params.crossPercentage/2)
                
                % Select parents
                ind1 = this.selection(cFront);
                ind2 = this.selection(cFront);
                
                parent1 = this.states.x(ind1,:); % First parent
                parent2 = this.states.x(ind2,:); % Second parent
                
                alpha = unifrnd(-this.params.crossRange, 1+this.params.crossRange, size(parent1)); % Index alpha
                
                offspring1 = alpha.*parent1+(1-alpha).*parent2; % First offspring position
                offspring2 = alpha.*parent2+(1-alpha).*parent1; % Seond offspring position
                
                % Saturate offsprings at boundaries
                offspring1 = min(max(offspring1, x_lb), x_ub);
                offspring2 = min(max(offspring2, x_lb), x_ub);
                
                % Append offspring positions to crossover position state matrix
                this.states.x_c = [this.states.x_c;offspring1;offspring2];
                
            end
            
            % Loop over mutation particles
            for j = 1:this.params.popSize-ceil(this.params.popSize*this.params.mutationPercentage)
                
                % Select random individuum
                xrand = this.states.x(randi([1 this.params.popSize]),:);
                
                % Mutate it
                mutant = xrand+this.params.mutationRange*(x_ub-x_lb).*randn(size(xrand));
                
                % Saturate mutant
                mutant = min(max(mutant, x_lb), x_ub);
                
                this.states.x_m = [this.states.x_m;mutant];
            end
            
            this.states.x = [this.states.x_c;this.states.x_m];
            
            % Integer variables are rounded
            if ~isempty(vartype)
                for j = 1:this.params.popSize
                    for m = 1:length(x_lb)
                        if strcmpi(vartype{m}, 'int')
                            this.states.x(j, m) = round(this.states.x(j, m));
                        end
                    end
                end
            end

            % Store particle positions as samples
            samples = this.states.x;
            
        
        end
        %------------------------------------------------------------------
        % PROCESS RESULTS
        %------------------------------------------------------------------
        function terminate = processResults(this, samples, objectiveValues)
            nObj = size(objectiveValues, 2);
            
            if ~this.states.initialized
                this.states.f = objectiveValues;
                this.states.x = samples;
            else
                % Combine parent and children population (R_t = P_t union Q_t)
                this.states.f = [this.states.f_temp;objectiveValues];
                this.states.x = [this.states.x_temp;samples];
            end
            
            this.states.initialized = true;
            
            % Non-dominated sorting
            [cFront, vCountFront]= NonDomSort(this);

            % Choose fronts for parent population
            vCumCountFront = cumsum(vCountFront);
            for i = 1:numel(vCumCountFront)
                if vCumCountFront(i)>= this.params.popSize
                    iLastFront = i;
                    break
                end
            end
            
            % Crowding distance sorting (last front only?)
            % iFront = iLastFront;
            for iFront = 1:iLastFront
                [cFront]= CrowDistSort(this, nObj, cFront, vCountFront, iFront);
            end
           

            % Fill parent population
            idxParents = NaN(this.params.popSize, 1);
            for i = 1:iLastFront
                if i==1
                    idxParents(1:vCumCountFront(i)) = cFront{i};
                elseif i == iLastFront
                    remain = this.params.popSize-vCumCountFront(i-1);
                    idxParents(vCumCountFront(i-1)+1:end) = cFront{i}(1:remain);
                else
                    idxParents(vCumCountFront(i-1)+1:vCumCountFront(i)) = cFront{i};
                end
            end
  
            this.states.x = this.states.x(idxParents,:);
            this.states.f = this.states.f(idxParents,:);
            
            terminate = false;

            
        end
        
    end
    %----------------------------------------------------------------------
    methods(Access = private)
        
        function  [cFront, vCountFront]= NonDomSort(this)
        % Fast non-dominated sorting
            vCountFront = [];
            f = this.states.f;
            ind_org = [1:size(f, 1)]; % original indices
            ind_red = ind_org;       % reduced set of original indices
            i = 1;
            
            while sum(vCountFront)<size(f, 1)
                
                ind_front = this.paretoSort(f(ind_red,:)); % indices of front related to reduced set  
                cFront{i}= ind_red(ind_front);
                vCountFront(i) = numel(cFront{i});
                ind_red = setdiff(ind_red, cFront{i});
                
%                 plot(this.states.f(cFront{i}, 1), this.states.f(cFront{i}, 2), '*-')
%                 hold on
                
                i = i+1;
            end
        end
        
        function ind = selection(this, cFront)
            indDuelist1 = randi([1 this.params.popSize]);
            indDuelist2 = randi([1 this.params.popSize]);

            dom = this.states.f(indDuelist1, :) >= this.states.f(indDuelist2, :);

            if all(dom)
                ind = indDuelist2;
            elseif all(~dom)
                ind = indDuelist1;
                
            elseif indDuelist1<indDuelist2
                ind = indDuelist1;
            else
                ind = indDuelist2;
            end
            
            return
%             else
%                 [front1, pos1] = ismember(indDuelist1, cFront{1});
%                 [front2, pos2] = ismember(indDuelist2, cFront{1});
%     
%                 if front1 && front2
%                     % check crowding
%                     if pos1 < pos2
%                         ind = pos1;
%                     else
%                         ind = pos2;
%                     end
%                 elseif(rand < 0.5)
%                     ind = indDuelist2;
%                 else
%                     ind = indDuelist1;
%                 end

            if(rand < 0.5)
                ind = indDuelist2;
            else
                ind = indDuelist1;
            end
        end
            
        function  [cFront]= CrowDistSort(this, nObj, cFront, vCountFront, iFront)
        % Crowding Distance Sorting 
            
            nFront = vCountFront(iFront); % number of solutions in front set
            idxComb = cFront{iFront};     % index of solutions in combined set R_t
            CrowdDist = zeros(nFront, 1);  % initialize crowding distance

            for m = 1:nObj
                [~, idxFront]= sortrows(this.states.f(idxComb, 1:nObj), m);     % sort using objective value
                CrowdDist(idxFront(1)) = inf;                        % so that boundary points are always selected
                CrowdDist(idxFront(nFront)) = inf;
                for j = 2:(nFront-1)
                    CrowdDist((idxFront(j)))... % for all other points
                        = CrowdDist((idxFront(j)))...
                        +(this.states.f(idxComb(idxFront(j+1)), m)...
                        -this.states.f(idxComb(idxFront(j-1)), m));
                end
            end

            [~, index] = sort(CrowdDist);
            cFront{iFront}= idxComb(flipud(index));
            
        end

    end
end


