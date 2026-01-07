% EngiO - Engineering Optimization framework 
% Copyright C 2020 Institute of Structural Analysis, Leibniz University Hannover 
%
% This program is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by the Free Software Foundation, either version 3 of the License, or at your option any later version.
% 
% This program is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
% 
% You should have received a copy of the GNU General Public License along with this program. If not, see <https://www.gnu.org/licenses/>. 

% AUTHOR: Benedikt Hofmeister

% Determinitic Performs unconstrained single-objective Deterministic Algorithm Optimization
% Derived from BASE CLASS Optimizer
%
% LITERATURE:
% - 
%
% AUTHOR:
% Benedikt Hofmeister (b.hofmeister@isd.uni-hannover.de)
% Institute of Structural Analysis
% Leibniz Universität Hannover
%
% RELEASE INFORMATION:
% Initially released: 2019-03-31 (bho)

classdef DeterministicHexagon < Optimizer
    methods
        function this = DeterministicHexagon()
            this.defaultparams = struct('nTrack', 5, ...      % local minima to track
                                    'nResolution', 2^24 ...  % resolution of the grid
                                    );

        end
        
        function initialize(this, nObj, vartype, x_lb, x_ub)
            nDims = numel(x_lb);
            if nDims ~= 2
                error('only 2 dimensions supported')
            end
            
            this.states = struct('fBest', Inf, ...
                                 'viResolution', zeros(3), ...  % allocate space for resolution vector
                                 'miSampleCache', [], ...            % cache for sample coordinates
                                 'mfSampleCache', [], ...            % cache for sample coordinates
                                 'vfObjectiveValues', []);           % cache for objective values
            
            % Initialize resolution per dimension
            % Use given resolution for real dimensions
            this.states.viResolution = repelem(this.params.nResolution, 2);
            
            % Initialize step sizes to half the search space
            this.states.viStep = floor(([this.states.viResolution, this.states.viResolution(1)]+1) / 2);
            
            this.states.mAxes = [1 0; 0.5 sin(acos(0.5)); 0.5 -sin(acos(0.5))];

        end
        
        function samples = generateSamples(this, nObj, vartype, x_lb, x_ub)
            % First the algorithm chooses the bases for a variation
            
            % Initialize and use all previous locations initially
            viBases = [0 0 0; this.states.miSampleCache];
            
            % If we have enough samples already, only use best ones
            if numel(this.states.miSampleCache) > 0
                if numel(this.states.miSampleCache(:, 1)) > this.params.nTrack
                    % Sort by minima
                    [vfSortedMins, viSortedIndices] = sort(this.states.vfObjectiveValues);
                    viBases = this.states.miSampleCache(viSortedIndices(1:this.params.nTrack),:);
                end
            end
            
            % Now the bases are fixed and the samples are created by
            % Variation along the problem axes
            
            mfSamples = [0 0]; % stores sampling positions
            miSamples = [0 0 0]; % stores sampling positions
            
            for viBaseT = viBases'
                viBase = viBaseT';
                
                % Move base back to even grid
                viBase = round(viBase ./ this.states.viStep) .* this.states.viStep;
                
                % Wiggle each dimension up and down
                for iDim = [1 : 3]
                    viSample = viBase;
                    iBase = viSample(iDim);
                    % Wiggle up and sample
                    viSample(iDim) = iBase + this.states.viStep(iDim);
                    % Save to sample list
                    
                    % Project on hexagonal grid
                    point = round(viSample*this.states.mAxes, 2);
                    miSamples = [miSamples; viSample];
                    mfSamples = [mfSamples ; point];
                    % Wiggle down and sample
                    viSample(iDim) = iBase - this.states.viStep(iDim);
                    % Project on hexagonal grid
                    point = round(viSample*this.states.mAxes, 2);
                    % Save to sample list
                    miSamples = [miSamples; viSample];
                    mfSamples = [mfSamples ; point];
                end
            end
            
            mfFinalSamples = [];
            miFinalSamples = [];
            
            for iSample = 1:size(mfSamples, 1)
                accepted = true;
                for iDim = 1:2
                    if mfSamples(iSample, iDim) > this.states.viResolution(iDim)/2
                        accepted = false;
                    end
                    if mfSamples(iSample, iDim) < - this.states.viResolution(iDim)/2
                        accepted = false;
                    end
                end
                if accepted
                    mfFinalSamples = [mfFinalSamples ; mfSamples(iSample,:) + this.states.viResolution/2];
                    miFinalSamples = [miFinalSamples; miSamples(iSample,:)];
                end
            end
            
            % Deduplicate samples using cache
            if numel(this.states.miSampleCache)
                [mfDedupSamples, indices] = setdiff(mfFinalSamples, this.states.mfSampleCache, 'rows');
                miDedupSamples = miFinalSamples(indices, :);
            else
                mfDedupSamples = mfFinalSamples;
                miDedupSamples = miFinalSamples;
             end
            
            % Filter samples and output
            samples = [];
            for iSample = 1:size(mfDedupSamples, 1)
                viSample = miDedupSamples(iSample, :);
                vfSample = mfDedupSamples(iSample, :);
                
                % We did not sample here before, put this sample to the cache
                this.states.miSampleCache = [this.states.miSampleCache; viSample];
                this.states.mfSampleCache = [this.states.mfSampleCache; vfSample];
                % Transform samples to floating point
                samples = [samples; vfSample ./ (this.states.viResolution) .* (x_ub-x_lb) + x_lb];
            end
            
        end
        
        function terminate = processResults(this, samples, objectiveValues)
            % Append results to objective value cache
            this.states.vfObjectiveValues = [this.states.vfObjectiveValues; objectiveValues];
            
            % Get minimum objective value
            fMin = min(objectiveValues);
            
            % Check if we have a new minimum
            if fMin < this.states.fBest
                this.states.fBest = fMin;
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
end