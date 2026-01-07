function [mSamples, cvDetValues, cmOptima] ...
    = MCPatternSearch(det_fun, prob_fun, nTrack, cMCSamples, x_lb, x_ub, nMaxSamples,varargin)
    opti = Optimizer();
    nResolution = 2^24;
    nDims = numel(x_lb);
    numKernels = 1;
    mfInitialPopulation = []; 
    
    %Check for other necessary options
    if ~isempty(varargin)
        ivarargin = 1;
        while ivarargin <=length(varargin{1})
            if strcmp(varargin{1}{ivarargin},'Parpool')
                %Check if Parallell computing is necessary 
                numKernels = varargin{1}{ivarargin+1}; 
                ivarargin = ivarargin+2;
            elseif strcmp(varargin{1}{ivarargin},'Resolution')
                %Define the Resolution
                nResolution = varargin{1}{ivarargin+1};
                ivarargin = ivarargin+2;
            elseif strcmp(varargin{1}{ivarargin},'Population')
                %Define initial Population 
                mfInitialPopulation = varargin{1}{ivarargin+1};
                ivarargin = ivarargin+2;
            else 
                disp(['Unknow call ',varargin{1}{ivarargin}]);
            end
        end
    end
    delete(gcp('nocreate'))
    if numKernels~=1
        parpool('local', numKernels);
    end

    %Check if Progress bar visualisation is available 
    try 
        strCR = textprogressbar(1,1,0,0);
        bProgressbar = true;
        if numKernels~=1
            bProgressbar = false;
        end
    catch Me
        bProgressbar = false;
    end
            
    cvfObjectiveValues = {};
    for iMC = 1:numel(cMCSamples)
        cvfObjectiveValues{iMC}=[];
    end

    fBest = Inf;
    viResolution = zeros(1,nDims);
    miSampleCache = [];
    
    cvDetValues = {};
    mSamples = [];
            
    if length(nResolution)==1
        viResolution = ones(1,nDims) * nResolution;
        viStep = floor((viResolution+1) / 2);
        
        viBases = viStep;
    else
        viResolution = ones(1,nDims) .* nResolution;
        viStep = floor((viResolution+1) / 2);
        
        viBases = viStep;
    end

    iOffset1 = 0;
    viHallOfFame = [];
    
    bTerminate = false;
    while ~bTerminate
        miSamples = []; % stores sampling positions
        for sampleIndex = viHallOfFame%viBaseT=viBases'
            viBase = miSampleCache(sampleIndex,:);%viBaseT';
            % Move base back to even grid
            viBase = round(viBase ./ viStep) .* viStep;
            % Confine bases to be inside the search space
            viBase = max(min(viBase, viResolution ), zeros(size(viResolution)));
            % Take care of initialization by adding the sample itself
            % This will be filtered out when already in cache
            miSamples = [miSamples ; viBase];
            % Wiggle each dimension up and down
            for iDim = [1 : numel(viBase)]
                viSample = viBase;
                iBase = viSample(iDim);
                % Wiggle up and sample
                viSample(iDim) = min(iBase + viStep(iDim), viResolution(iDim));
                % Save to sample list
                miSamples = [miSamples ; viSample];
                % Wiggle down and sample
                viSample(iDim) = max(iBase - viStep(iDim), 0);
                % Save to sample list
                miSamples = [miSamples ; viSample];
            end
        end
        % Starting condition: center of search space
        if numel(viHallOfFame) == 0
            miSamples = viBases;
        end

        %Add initial Population if necessary 
        if ~isempty(mfInitialPopulation)
            miSamples = [miSamples;mfInitialPopulation];
            mfInitialPopulation = []; 
        end
        % Deduplicate samples using cache
        if numel(miSampleCache)
            miDedupSamples = setdiff(miSamples, miSampleCache, 'rows');
        else
            miDedupSamples = miSamples;
        end
        if ~isempty(miDedupSamples)
        
            % Filter samples and output
            samples = [];
            for viSampleT = miDedupSamples'
                viSample = viSampleT';
                % We did not sample here before, put this sample to the cache
                miSampleCache = [miSampleCache; viSample];
                % Transform samples to floating point
                samples = [samples; viSample ./ (viResolution) .* (x_ub-x_lb) + x_lb];
            end
            
            %Evaluate 
            iOffset2 = size(mSamples,1);            
            if numKernels~=1
                parfor iSample = 1:size(samples,1) %%%%%
                    cvDetValues{iOffset2 + iSample} = det_fun(samples(iSample,:), iSample);
                    mSamples(iOffset2 + iSample, :) = samples(iSample,:);
                end
            else
                for iSample = 1:size(samples,1) %%%%%
                    cvDetValues{iOffset2 + iSample} = det_fun(samples(iSample,:), iSample);
                    mSamples(iOffset2 + iSample, :) = samples(iSample,:);
                end
            end

            %Update Progressbar
            if bProgressbar
                strCR = textprogressbar(size(miSampleCache,1),nMaxSamples,strCR,'Optimisation');
            else
                disp(['Reached ',num2str(size(miSampleCache,1)),' Samples'])
            end

            if size(miSampleCache,1) > nMaxSamples
                samples = samples(1:end + (nMaxSamples - size(miSampleCache,1)), :);
                bTerminate = true;
            end

            % evaluate error function values for each of the MC points
            viUpdateHallOfFame = [];
            cmOptima = {};

            % If we have enough samples already, only use best ones
            if numel(miSampleCache(:, 1)) > nTrack
                for iMCSample = 1:numel(cMCSamples)
                    vfObjectiveValues = cellfun(@(x)(prob_fun(x, cMCSamples{iMCSample} )), cvDetValues(iOffset1+1:end), 'UniformOutput', false);
                    vfObjectiveValues = reshape(cell2mat(vfObjectiveValues), numel(vfObjectiveValues{1}), numel(vfObjectiveValues))';
                    
                    vfObjectiveValues = [cvfObjectiveValues{iMCSample};vfObjectiveValues];
                    nLoopSamples = size(cvfObjectiveValues{iMCSample},1);
                    cvfObjectiveValues{iMCSample} = vfObjectiveValues;
                    % Sort by minima
                    if size(vfObjectiveValues,2) > 1
                        viTrackedSamples = [];
                        afPossibleSamples = vfObjectiveValues(unique([viHallOfFame,nLoopSamples+1:length(vfObjectiveValues)]),:);
                        while(numel(viTrackedSamples) < nTrack) 
							% filter all tracked samples from frontier
							viUntrackedSamples = setdiff(1:size(afPossibleSamples,1), viTrackedSamples);
							% pareto sort to find secondary frontier
                            viSortedIndices = opti.paretoSort(afPossibleSamples(viUntrackedSamples, :));
							% add secondary frontier to list of tracked points
                            if all(isinf(afPossibleSamples(viUntrackedSamples)))
                                if isempty(viTrackedSamples)
                                    viTrackedSamples = [viTrackedSamples, viUntrackedSamples(viSortedIndices)];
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
                        [vfSortedMins, viSortedIndices] = sort(vfObjectiveValues);
                        viUpdateHallOfFame = [viUpdateHallOfFame, viSortedIndices(1:nTrack)];

%                         cmOptima{iMCSample} = mSamples(viSortedIndices(1:nTrack), :);
                    end
                end
                iOffset1 = numel(miSampleCache(:, 1));
            else
                viUpdateHallOfFame = 1:size(miSampleCache, 1);
            end

            viHallOfFame = reshape(unique(viUpdateHallOfFame),[1,length(unique(viUpdateHallOfFame))]);
        else
            % Find out which dimension has the largest step#
            if length(nResolution)==1
                [iMaxStep, iMaxDim] = max(viStep);
            else
                [~, isort] = sort(viStep./(floor((viResolution+1) / 2)),'descend');
                iMaxDim = find(viStep(isort)~=1,1);
                iMaxStep = viStep(isort(iMaxDim));
                iMaxDim = isort(iMaxDim);
                if isempty(iMaxStep)
                    iMaxStep = 0;
                end
            end
            bTerminate = true;
            
            % If not lowest resolution reached
            if iMaxStep > 1 || iOffset1==0
                bTerminate = false;
                
                % Reduce largest step by factor 2
                viStep(iMaxDim) = floor(viStep(iMaxDim)/ 2);
            end
            
            if bTerminate
                break;
            end
        end

    end

    %% Do a final pareto sorting 
    for iMCSample = 1:numel(cMCSamples)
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
            cmOptima{iMCSample} = mSamples(viSortedIndices,:);
        else
            [vfSortedMins, viSortedIndices] = sort(vfObjectiveValues);
%             viUpdateHallOfFame = [viUpdateHallOfFame, viSortedIndices(1:nTrack)];

            cmOptima{iMCSample} = mSamples(viSortedIndices(1:nTrack), :);% mSamples(viSortedIndices(1:nTrack), :);
        end
    end


end
