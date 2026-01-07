% EngiO - Engineering Optimization framework 
% Copyright C 2020 Institute of Structural Analysis, Leibniz University Hannover 
%
% This program is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by the Free Software Foundation, either version 3 of the License, or at your option any later version.
% 
% This program is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
% 
% You should have received a copy of the GNU General Public License along with this program. If not, see <https://www.gnu.org/licenses/>. 

classdef GlobalPatternMO < Optimizer
    % GLOBALPATTERNMO is a multi-objective version of GLOBALPATTERN. It is
    % derived from Optimizer.
    %
    % LITERATURE:
    %   not yet published.
    
    methods(Access = public)
        function this = GlobalPatternMO()
            
            this.defaultparams = struct('nTrack',      50, ...  % Local minima to track
                'nResolution',   2^20 ...                      % Resolution of the grid
                );
            
        end
        
        function initialize(this, nObj, vartype, x_lb, x_ub)
            
            nDims = numel(x_lb);
            
            this.states = struct('viResolution', zeros(nDims), ...  % Allocate space for resolution vector
                'miSampleCache', [], ...           % Cache for sample coordinates
                'vfObjectiveValues', [], ...       % Cache for objective values
                'viHallOfFame', [] ...            % Indices of samples currently on the front
                );
            
            % Initialize resolution per dimension
            % Use given resolution for real dimensions
            this.states.viResolution = ones(1,nDims) * this.params.nResolution;
            % Use actual resolution for integer dimensions
            if ~isempty(vartype)
                for m = 1:nDims
                    if strcmpi(vartype{m}, 'real')
                        this.states.viResolution(m) = this.params.nResolution;
                    elseif strcmpi(vartype{m}, 'int')
                        this.states.viResolution(m) = x_ub(m) - x_lb(m);
                    end
                end
            end
            
            % Initialize step sizes to half the search space
            this.states.viStep = floor((this.states.viResolution+1) / 2);
            
            this.states.viHallOfFame = [];
            
        end
        
        function samples = generateSamples(this, nObj, vartype, x_lb, x_ub)
            
            % Create samples by variation along the problem axes
            miSamples = zeros(numel(this.states.viHallOfFame)*(1+2*numel(x_lb)), numel(x_lb)); % Stores sampling positions
            
            iSample = 1;
            
            % Use sample indices from hall of fame
            for sampleIndex = this.states.viHallOfFame
                viBase = this.states.miSampleCache(sampleIndex,:);
                
                % Move base back to even grid
                viBase = round(viBase ./ this.states.viStep) .* this.states.viStep;
                
                % Confine bases to be inside the search space
                viBase = max(min(viBase, this.states.viResolution ), zeros(size(this.states.viResolution)));
                
                % Take care of initialization by adding the sample itself
                % This will be filtered out when already in cache
                miSamples(iSample, :) = viBase;
                iSample = iSample + 1;
                
                % initialize the list of modified samples
                miModified = zeros(numel(viBase)*2, numel(viBase));
                
                % Wiggle each dimension up and down
                for iDim = 1 : numel(viBase)
                    viSample = viBase;
                    iBase = viSample(iDim);
                    % Wiggle up and sample
                    viSample(iDim) = min(iBase + this.states.viStep(iDim), this.states.viResolution(iDim));
                    % Save to sample list
                    miSamples(iSample, :) = viSample;
                    iSample = iSample + 1;
                    % Wiggle down and sample
                    viSample(iDim) = max(iBase - this.states.viStep(iDim), 0);
                    % Save to sample list
                    miSamples(iSample, :) = viSample;
                    iSample = iSample + 1;
                end
            end
            
            % Starting condition: center of search space
            if numel(this.states.viHallOfFame) == 0
                miSamples = this.states.viStep;
            end
            
            
            % Deduplicate samples using cache
            if numel(this.states.miSampleCache)
                miDedupSamples = setdiff(miSamples, this.states.miSampleCache, 'rows');
            else
                miDedupSamples = miSamples;
            end
            
            % Filter samples and output
            samples = [];
            
            % We did not sample here before, put samples to the cache
            this.states.miSampleCache = [this.states.miSampleCache; miDedupSamples];
            
            for iSample = 1:size(miDedupSamples,1)
                viSample = miDedupSamples(iSample,:);
                
                % Transform samples to floating point
                samples(end+1,:) = viSample ./ (this.states.viResolution) .* (x_ub-x_lb) + x_lb;
            end
            
        end
        
        function terminate = processResults(this, samples, objectiveValues)
            
            nObj = size(objectiveValues, 2);
            
            % Append results to objective value cache
            this.states.vfObjectiveValues = [this.states.vfObjectiveValues; objectiveValues];
            
            % Initialize new hall of fame
            viUpdateHallOfFame = [];
            
            % initially, all indices are available for the hall of fame
            viAvailableIndices = 1:size(this.states.vfObjectiveValues, 1);
            
            % iteratively take pareto frontiers until nTrack points are reached
            while (numel(viUpdateHallOfFame) < this.params.nTrack) && numel(viAvailableIndices)>0
                % get pareto frontier using available indices
                viParetoIndices = this.paretoSort(this.states.vfObjectiveValues(viAvailableIndices, :));
                
                % append to hall of fame
                viUpdateHallOfFame = [viUpdateHallOfFame, viAvailableIndices(viParetoIndices)];
                
                % remove those indices from the available ones
                viAvailableIndices = setdiff(viAvailableIndices, viAvailableIndices(viParetoIndices));
            end
            
            % check whether the solution has improved
            bImproved = numel(setdiff(viUpdateHallOfFame, this.states.viHallOfFame)) > 0;
            this.states.viHallOfFame = viUpdateHallOfFame;
                
            % return if there was an improvement
            if bImproved
                terminate = false;
                return
            end
            
            % Find out which dimension has the largest step
            [iMaxStep, iMaxDim] = max(this.states.viStep);
            
            terminate = true;
            
            % If not lowest resolution reached
            if iMaxStep > 1
                terminate = false;
                
                % Reduce largest step by factor 2
                this.states.viStep(iMaxDim) = floor(this.states.viStep(iMaxDim)/ 2);
            end
            
        end
        
    end
    
    % Helper functions
    methods(Access = private)
        
        function mCombinations = starsAndBars(this, nStars, nBars)
            
            if nBars == 0
                mCombinations = nStars;
                return
            end
            
            mCombinations = [];
            
            for iStars = 0:nStars
                mSubCombination = this.starsAndBars(nStars - iStars, nBars - 1);
                mCombinations = [mCombinations; repelem(iStars, size(mSubCombination, 1), 1), mSubCombination];
            end
        end
        
    end
end