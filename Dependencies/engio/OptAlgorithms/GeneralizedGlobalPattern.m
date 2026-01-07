classdef GeneralizedGlobalPattern < Optimizer
    % GLOBALPATTERN is a single-objective deterministic algorithm derived from OptDriver.
    %
    % LITERATURE:
    %   B. Hofmeister, M. Bruns, R. Rolfes (2019) Finite element model updating 
    %   using deterministic optimisation: A global pattern search approach,
    %   Engineering Structures (195)
    
    methods
        function this = GeneralizedGlobalPattern()
            
            this.defaultparams = struct('nTrack', 50, ...   % Local minima to track
                'nResolution', 2^24 );                      % Resolution of the grid
            
        end
        
        function initialize(this, nObj, vartype, x_lb, x_ub)
            
            % Initialize all states
            nDims = numel(x_lb);
            
            this.states = struct('fBest', Inf, ...                  % Current best objective value
                                 'viResolution', zeros(nDims), ...  % Allocate space for resolution vector
                                 'miSampleCache', [], ...           % Cache for sample coordinates
                                 'vfObjectiveValues', []);          % Cache for objective values
            % calculate pattern
            vBases = eye(nDims);
            vLastPointDir = ones(nDims,1);

            fDistance = norm(vBases(:,1) - vBases(:,2));
            lambdafun = @(x) (abs( norm(vLastPointDir * x - vBases(:,1)) - fDistance ) );
            x = fminsearch(lambdafun, 0);

            vRawPattern = vBases;
            vRawPattern(:,nDims+1) = vLastPointDir * x;
            mfPattern = vRawPattern - mean(vRawPattern,2);
            
            this.states.mfTransform = mfPattern(1:nDims, 1:nDims);

            % Initialize resolution per dimension
            % Use given resolution for real dimensions
            this.states.viResolution = ones(1,nDims) * this.params.nResolution;
                        
            % Initialize step sizes to half the search space
            this.states.viStep = floor((ones(1,nDims+1) * this.params.nResolution+1) / 2);
        end
        
        function samples = generateSamples(this, nObj, vartype, x_lb, x_ub)
            
            % First the algorithm chooses the bases for a variation
            
            % Initialize and use all previous locations initially
            viBases = [zeros(1, numel(x_lb)); this.states.miSampleCache];
            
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
            
            miSamples = []; % stores sampling positions
            
            for iBase = 1:size(viBases,1)
                viBase = viBases(iBase, :);
                
                % Take care of initialization by adding the sample itself
                % This will be filtered out when already in cache
                miSamples = [miSamples ; viBase];
                
                % move in axis directions
                for iDim = 1 : numel(x_lb)
                    viSample = viBase;
                    viSample(iDim) = viSample(iDim) + this.states.viStep(iDim);
                    miSamples = [miSamples ; viSample];
                end
                
                % move in last direction
                viSample = viBase - this.states.viStep(numel(x_lb) + 1);
                miSamples = [miSamples ; viSample];
            end
            
            % Deduplicate samples using cache
            if numel(this.states.miSampleCache)
                miDedupSamples = setdiff(miSamples, this.states.miSampleCache, 'rows');
            else
                miDedupSamples = miSamples;
            end
            
            % Filter samples and output
            samples = [];
            for viSampleT = miDedupSamples'
                viSample = viSampleT';
                
                % Transform samples to floating point
                vfCoordinates = viSample ./ (this.states.viResolution);
                vfPosition = (this.states.mfTransform * vfCoordinates')' .* (x_ub-x_lb) + (x_ub+x_lb)*.5;
                
                if any(vfPosition > x_ub) || any (vfPosition < x_lb)
                    continue
                end
                
                % We did not sample here before, put this sample to the cache
                this.states.miSampleCache = [this.states.miSampleCache; viSample];
                % Transform samples to floating point
                samples = [samples; vfPosition];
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