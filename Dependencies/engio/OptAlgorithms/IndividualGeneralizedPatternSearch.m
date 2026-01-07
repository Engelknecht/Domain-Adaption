function [x_opt,y_opt,mSamples] ...
    = IndividualGeneralizedPatternSearch(det_fun, nTrack, x_lb, x_ub, nMaxSamples,varargin)

    opti = Optimizer();

    nResolution = 2^24;
    nDims = numel(x_lb);
    
    vBases = eye(nDims);
    vLastPointDir = ones(nDims,1);

    fDistance = norm(vBases(:,1) - vBases(:,2));
    lambdafun = @(x) (abs( norm(vLastPointDir * x - vBases(:,1)) - fDistance ) );
    x = fminsearch(lambdafun, 0);

    vRawPattern = vBases;
    vRawPattern(:,nDims+1) = vLastPointDir * x;
    mfPattern = vRawPattern - mean(vRawPattern,2);

    mfTransform = mfPattern(1:nDims, 1:nDims);
    
    fBest = Inf;
    viResolution = zeros(nDims);
    miSampleCache = [];
    
    cvDetValues = [];
    cvfObjectiveValues = {[]};
    mSamples = [];
            
    viResolution = ones(1,nDims) * nResolution;
    viStep = floor((ones(1,nDims+1) * nResolution+1) / 2);
    
    viHallOfFame = [];
    iOffset1 = 0;

    %Check if Parallell computing is necessary 
    if ~isempty(varargin)
        numKernels = varargin{1}; 
    else
        numKernels = 1;
    end
    delete(gcp('nocreate'))
    if numKernels~=1
        parpool('local', numKernels);
    end

    bTerminate = false;
    while ~bTerminate
        miSamples = []; % stores sampling positions

        % Use sample indices from hall of fame
        for sampleIndex = viHallOfFame
            viBase = miSampleCache(sampleIndex,:);

            % Take care of initialization by adding the sample itself
            % This will be filtered out when already in cache
            miSamples(end+1, :) = viBase;

            % move in axis directions
            for iDim = 1 : numel(x_lb)
                viSample = viBase;
                viSample(iDim) = viSample(iDim) + viStep(iDim);
                miSamples = [miSamples ; viSample];
            end

            % move in last direction
            viSample = viBase - viStep(numel(x_lb) + 1);
            miSamples = [miSamples ; viSample];
        end

        % Starting condition: center of search space
        if numel(viHallOfFame) == 0
            miSamples = zeros(1, numel(x_lb));%viStep
        end

        % Deduplicate samples using cache
        if numel(miSampleCache)
            miDedupSamples = setdiff(miSamples, miSampleCache, 'rows');
        else
            miDedupSamples = miSamples;
        end
        
        % Filter samples and output
        samples = [];
        for viSampleT = miDedupSamples'
            viSample = viSampleT';

            % Transform samples to floating point
            vfCoordinates = viSample ./ (viResolution);
            vfPosition = (mfTransform * vfCoordinates')' .* (x_ub-x_lb) + .5*(x_ub+x_lb);

            if any(vfPosition > x_ub) || any (vfPosition < x_lb)
                continue
            end

            % We did not sample here before, put this sample to the cache
            miSampleCache = [miSampleCache; viSample];
            % Transform samples to floating point
            samples = [samples; vfPosition];
        end
            
        if ~isempty(samples)
            
            iOffset2 = size(mSamples,1);
            
            if numKernels~=1
                parfor iSample = 1:size(samples,1) 
                    cvDetValues(iOffset2 + iSample,:) = det_fun(samples(iSample,:), iSample);
                    mSamples(iOffset2 + iSample, :) = samples(iSample,:);
                end
            else
                for iSample = 1:size(samples,1) 
                    cvDetValues(iOffset2 + iSample,:) = det_fun(samples(iSample,:), iSample);
                    mSamples(iOffset2 + iSample, :) = samples(iSample,:);
                end
            end
            disp(['Reached ',num2str(size(miSampleCache,1)),' Samples'])
            if size(miSampleCache,1) > nMaxSamples
                samples = samples(1:end + (nMaxSamples - size(miSampleCache,1)), :);
                bTerminate = true;
            end

            % evaluate error function values for each of the MC points
            viUpdateHallOfFame = [];
            
            cmOptima = {};

            % If we have enough samples already, only use best ones
            if numel(miSampleCache(:, 1)) > nTrack
                for iMCSample = 1
                    vfObjectiveValues = cvDetValues;
%                     vfObjectiveValues = reshape(cell2mat(vfObjectiveValues), numel(vfObjectiveValues{1}), numel(vfObjectiveValues))';
                    
%                     vfObjectiveValues = [cvfObjectiveValues{iMCSample};vfObjectiveValues];
                    nLoopSamples = size(cvfObjectiveValues{iMCSample},1);
                    cvfObjectiveValues{iMCSample} = vfObjectiveValues;
                    % Sort by minima
                    if size(vfObjectiveValues,2) > 1

                        viTrackedSamples = [];
                        afPossibleSamples = vfObjectiveValues(unique([viHallOfFame,nLoopSamples+1:size(vfObjectiveValues,1)]),:);

                        while(numel(viTrackedSamples) < nTrack) 
							% filter all tracked samples from frontier
							viUntrackedSamples = setdiff(1:size(afPossibleSamples,1), viTrackedSamples);
							% pareto sort to find secondary frontier
                            viSortedIndices = opti.paretoSort(afPossibleSamples(viUntrackedSamples, :));
							% add secondary frontier to list of tracked points
                            if all(isinf(afPossibleSamples(viUntrackedSamples))) || all(isnan(afPossibleSamples(viUntrackedSamples)))
                                if isempty(viTrackedSamples)
                                    viTrackedSamples = [viTrackedSamples, viUntrackedSamples];
                                end
                                break;
                            end
                            viTrackedSamples = [viTrackedSamples, viUntrackedSamples(viSortedIndices)];
                            if isempty(setdiff(1:size(afPossibleSamples,1),viTrackedSamples))
                                break;
                            end
                        end

                        %Search where this is in the original mSamples
                        %matrix
                        ifind = find(all(ismember(vfObjectiveValues,afPossibleSamples(viTrackedSamples,:))'));

                        viUpdateHallOfFame = [viUpdateHallOfFame, ifind];%viTrackedSamples];
%                         cmOptima{iMCSample} = mSamples(viUpdateHallOfFame, :);
                    else


                        afPossibleSamples = vfObjectiveValues(unique([viHallOfFame,nLoopSamples+1:length(vfObjectiveValues)]),:);

                        [vfSortedMins, viSortedIndices] = sort(afPossibleSamples);
                        ifind = find(ismember(vfObjectiveValues,afPossibleSamples(viSortedIndices(1:nTrack),:))');

                        viUpdateHallOfFame = [viUpdateHallOfFame, ifind];

%                         cmOptima{iMCSample} = mSamples(viSortedIndices(1:nTrack), :);
                    end
                end
                iOffset1 = numel(miSampleCache(:, 1));
            else
                viUpdateHallOfFame = 1:size(miSampleCache, 1);
            end

            viHallOfFame = unique(viUpdateHallOfFame);
        else
            % Find out which dimension has the largest step
            [iMaxStep, iMaxDim] = max(viStep);
            
            bTerminate = true;
            
            % If not lowest resolution reached
            if iMaxStep > 1
                bTerminate = false;
                
                % Reduce largest step by factor 2
                viStep(iMaxDim) = floor(viStep(iMaxDim)/ 2);
            end
            
            if bTerminate
                break;
            end
        end
    end


% sample T MC points from Gaussian distributions

% evaluate design points in each iteration

    %% Do a final pareto sorting 
    cmOptima = {};
    for iMCSample = 1%:numel(cMCSamples)
%         vfObjectiveValues = cellfun(@(x)(prob_fun(x, cMCSamples{iMCSample} )), cvDetValues(viHallOfFame), 'UniformOutput', false);
%         vfObjectiveValues = reshape(cell2mat(vfObjectiveValues), numel(vfObjectiveValues{1}), numel(vfObjectiveValues))';
        
        vfObjectiveValues = cvfObjectiveValues{iMCSample};

        % Sort by minima
        if size(vfObjectiveValues,2) > 1
			% pareto sort to find secondary frontier
            viSortedIndices = opti.paretoSort(vfObjectiveValues);
			% add secondary frontier to list of tracked points
%             viTrackedSamples = [viHallOfFame(viSortedIndices)];
%             cmOptima{iMCSample} = mSamples(viTrackedSamples, :);
            x_opt = mSamples(viSortedIndices,:);
            y_opt = vfObjectiveValues(viSortedIndices,:);
        else
            [vfSortedMins, viSortedIndices] = sort(vfObjectiveValues);
%             viUpdateHallOfFame = [viUpdateHallOfFame, viSortedIndices(1:nTrack)];

            cmOptima{iMCSample} = mSamples(viSortedIndices(1), :);% mSamples(viSortedIndices(1:nTrack), :);
        end
    end



% track each best MC point, use secondary best points, until at least T
% points are tracked

% if no change, reduce step width

% stop algorithm when only best points from MC are tracked

% -> only parameter is the number of MC points

end

