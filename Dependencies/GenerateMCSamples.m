function [c_mc,cSamplingBaseRef,cSamplingBaseAna] = GenerateMCSamples(nMC,nSensors,aiModeIndices,aiModePairs,afReferenceFreqs,afAnalysisFreqs,...
    afReferenceStds,afAnalysisStds,afReferenceModes,afAnalysisModes,cRefCov,cAnaCov,varargin)
    
    %Create Sampling Input
    cSamplingBaseRef = {};
    cSamplingBaseAna = {};
    aiModeTriplets = [];
    mfRandFreqRef = rand(nMC, numel(aiModeIndices));
    cmfRandModeRef = cell([length(aiModeIndices),1]);
    afReferenceModes = afReferenceModes(:)';
    if ~isempty(afAnalysisFreqs)
        afAnalysisModes = afAnalysisModes(:)';
        mfRandFreqAna = rand(nMC, numel(aiModeIndices));
        cmfRandModeAna = cell([length(aiModeIndices),1]);
    end

    %Check if anything is not available due to NaN
    aiIsnan = find(~isnan([afReferenceFreqs]));
    zwsave = afReferenceFreqs;
    aiModePairs(isnan(zwsave(aiModePairs))) = []; 
    aiModeIndices(find(isnan([afReferenceFreqs]))) = []; 

    %Read varargin
    iInp = 1;
    while iInp <length(varargin)
        if strcmp(varargin{iInp},'aiModeTriplets')
            aiModeTriplets = varargin{iInp+1};
            iInp = iInp+2;
        elseif strcmp(varargin{iInp},'InputUncertainty')
            mfRandFreqRef = varargin{iInp+1}{1}(:,aiIsnan);
            cmfRandModeRef = varargin{iInp+1}{2}(aiIsnan);
            iInp = iInp+2;
            if ~isempty(afAnalysisFreqs)
                mfRandFreqAna = varargin{iInp+2}{1}(:,aiIsnan);
                cmfRandModeAna = varargin{iInp+2}{2}(aiIsnan);
                iInp = iInp+1;
            end
        end
        iInp = iInp+1;
    end
    
    %Check if only one data set should be sampled 
    if ~isempty(afAnalysisFreqs)
        %Generate Frequency Samples
        mfFreqRefMCSamples = norminv(mfRandFreqRef, afReferenceFreqs(aiIsnan), afReferenceStds(aiIsnan));
        mfFreqAnaMCSamples = norminv(mfRandFreqAna, afAnalysisFreqs(aiIsnan), afAnalysisStds(aiIsnan));
        %Generate Mode Shape Samples
        mfModeRefMCSamples = [];
        mfModeAnaMCSamples = [];
        %Single Modes 
        for iMode = setdiff(aiModeIndices,aiModeIndices([aiModePairs(:);aiModeTriplets(:)]))
            iiMode = find(aiModeIndices==iMode);
            %Make it symmetrical 
            mAnaCov = triu(cAnaCov{iiMode}, 0) + triu(cAnaCov{iiMode}, 1)';
            mRefCov = triu(cRefCov{iiMode}, 0) + triu(cRefCov{iiMode}, 1)';
            %Check if one of the matrix is not psd
            if any(eig(mAnaCov)<0)
                [V, D] = eig(mAnaCov);
                D(D < 0) = 0;
                % Reconstruct the matrix
                mAnaCov = V * D * V';
                warning('Cov Matrix was not psd')
            end

            if any(eig(mRefCov)<0)
                [V, D] = eig(mRefCov);
                D(D < 0) = 0;
                % Reconstruct the matrix
                mRefCov = V * D * V';
                warning('Cov Matrix was not psd')
            end

            %Sample
            % relative Regularisierung
            tol = 1e-12;
            eps = tol * max(diag(mAnaCov));
            mAnaCov = mAnaCov + eps * eye(size(mAnaCov));
            [cholCovAna,~] = cholcov(mAnaCov);
            % relative Regularisierung
            eps = tol * max(diag(mRefCov));
            mRefCov = mRefCov + eps * eye(size(mRefCov));
            [cholCovRef,~] = cholcov(mRefCov);
            if isempty(cmfRandModeRef{iMode})
                mfMCModeRef = randn(nMC,size(cholCovRef,1));
                mfMCModeAna = randn(nMC,size(cholCovAna,1));
                cmfRandModeRef{iMode} = mfMCModeRef;
                cmfRandModeAna{iMode} = mfMCModeAna;
            else
                mfMCModeRef = cmfRandModeRef{iMode};
                mfMCModeAna = cmfRandModeAna{iMode};
            end
            %New Sampling
            mfModeAnaMCSamples(:,(iiMode-1)*nSensors+(1:nSensors))=mfMCModeAna*cholCovAna+afAnalysisModes((iiMode-1)*nSensors+(1:nSensors));
            mfModeRefMCSamples(:,(iiMode-1)*nSensors+(1:nSensors))=mfMCModeRef*cholCovRef+afReferenceModes((iiMode-1)*nSensors+(1:nSensors));

            %Normalise
            for iMC = 1:nMC
                afInterpolatedModeAna = normaliseModes(mfModeAnaMCSamples(iMC,(iiMode-1)*nSensors+(1:nSensors))')';
                mfModeAnaMCSamples(iMC,(iiMode-1)*nSensors+(1:nSensors)) = sign(afInterpolatedModeAna*mfModeAnaMCSamples(iMC,(iiMode-1)*nSensors+(1:nSensors))') * afInterpolatedModeAna;
                afInterpolatedModeRef = normaliseModes(mfModeRefMCSamples(iMC,(iiMode-1)*nSensors+(1:nSensors))')';
                mfModeRefMCSamples(iMC,(iiMode-1)*nSensors+(1:nSensors)) = sign(afInterpolatedModeRef*mfModeRefMCSamples(iMC,(iiMode-1)*nSensors+(1:nSensors))') * afInterpolatedModeRef;
            end
        end
        %Mode Pairs (COV für Vektor 1 bei 19:32)
        warning('Check for the numbering in this, the first Mode in aiModePairs should also be the first in the cov matrix');
        for iMode = 1:size(aiModePairs,1)
            ModePair = aiModePairs(iMode,:);
            iiMode1 = ModePair(1);%find(aiModeIndices==ModePair(1));
            iiMode2 = ModePair(2);%find(aiModeIndices==ModePair(2));
            mAnaModeCombined = [afAnalysisModes((iiMode1-1)*nSensors+(1:nSensors)),afAnalysisModes((iiMode2-1)*nSensors+(1:nSensors))];
            mRefModeCombined = [afReferenceModes((iiMode1-1)*nSensors+(1:nSensors)),afReferenceModes((iiMode2-1)*nSensors+(1:nSensors))];
            %Make it symmetrical 
            mAnaCov = triu(cAnaCov{iiMode1}, 0) + triu(cAnaCov{iiMode1}, 1)';
            mRefCov = triu(cRefCov{iiMode1}, 0) + triu(cRefCov{iiMode1}, 1)';
            %Check if one of the matrix is not psd
            if any(eig(mAnaCov)<0)
                [V, D] = eig(mAnaCov);
                D(D < 0) = 0;
                % Reconstruct the matrix
                mAnaCov = V * D * V';
                warning('Cov Matrix was not psd')
            end

            if any(eig(mRefCov)<0)
                [V, D] = eig(mRefCov);
                D(D < 0) = 0;
                % Reconstruct the matrix
                mRefCov = V * D * V';
                warning('Cov Matrix was not psd')
            end

            % relative Regularisierung
            tol = 1e-12;
            eps = tol * max(diag(mAnaCov));
            mAnaCov = mAnaCov + eps * eye(size(mAnaCov));
            [cholCovAna,~] = cholcov(mAnaCov);
            % relative Regularisierung
            eps = tol * max(diag(mRefCov));
            mRefCov = mRefCov + eps * eye(size(mRefCov));
            [cholCovRef,~] = cholcov(mRefCov);
            if isempty(cmfRandModeRef{iMode})
                mfMCModeRef = randn(nMC,size(cholCovRef,1));
                mfMCModeAna = randn(nMC,size(cholCovAna,1));
                cmfRandModeRef{iMode} = mfMCModeRef;
                cmfRandModeAna{iMode} = mfMCModeAna;
            else
                mfMCModeRef = cmfRandModeRef{iMode};
                mfMCModeAna = cmfRandModeAna{iMode};
            end
            %New Sampling
            mPairModeAnaMCSamples=mfMCModeAna*cholCovAna+mAnaModeCombined;
            mPairModeRefMCSamples=mfMCModeRef*cholCovRef+mRefModeCombined;

            %Normalise 
            for iMC = 1:nMC
                afInterpolatedModeAna = normaliseModes(mPairModeAnaMCSamples(iMC,1:nSensors)')';
                mPairModeAnaMCSamples(iMC,1:nSensors) = sign(afInterpolatedModeAna*mPairModeAnaMCSamples(iMC,1:nSensors)') * afInterpolatedModeAna;
                afInterpolatedModeAna = normaliseModes(mPairModeAnaMCSamples(iMC,(nSensors+1):(2*nSensors))')';
                mPairModeAnaMCSamples(iMC,(nSensors+1):(2*nSensors)) = sign(afInterpolatedModeAna*mPairModeAnaMCSamples(iMC,(nSensors+1):(2*nSensors))') * afInterpolatedModeAna;
    
                afInterpolatedModeRef = normaliseModes(mPairModeRefMCSamples(iMC,1:nSensors)')';
                mPairModeRefMCSamples(iMC,1:nSensors) = sign(afInterpolatedModeRef*mPairModeRefMCSamples(iMC,1:nSensors)') * afInterpolatedModeRef;
                afInterpolatedModeRef = normaliseModes(mPairModeRefMCSamples(iMC,(nSensors+1):(2*nSensors))')';
                mPairModeRefMCSamples(iMC,(nSensors+1):(2*nSensors)) = sign(afInterpolatedModeRef*mPairModeRefMCSamples(iMC,(nSensors+1):(2*nSensors))') * afInterpolatedModeRef;
    
            end
    
            %Sort it in
            mfModeAnaMCSamples(:,(iiMode1-1)*nSensors+(1:nSensors)) = mPairModeAnaMCSamples(:,1:nSensors);
            mfModeRefMCSamples(:,(iiMode1-1)*nSensors+(1:nSensors)) = mPairModeRefMCSamples(:,1:nSensors);
            mfModeAnaMCSamples(:,(iiMode2-1)*nSensors+(1:nSensors)) = mPairModeAnaMCSamples(:,nSensors+1:end);
            mfModeRefMCSamples(:,(iiMode2-1)*nSensors+(1:nSensors)) = mPairModeRefMCSamples(:,nSensors+1:end);
    
            %Plot if necessary
            if false
                %Plot all 
                anaModeCombinedNormalised = normaliseModes(mAnaModeCombined(1:18)')*sign(mAnaModeCombined(1));
                figure
                for iplot = 1:nMC 
                    plot(mPairModeAnaMCSamples(iplot,:),'Color',[0.8,0.8,0.8]);hold on 
                end
                plot(anaModeCombinedNormalised,'k','LineWidth',1.2)
                %Orientation Plot
                figure 
                for iplot = 1:nMC 
                    plot(mPairModeAnaMCSamples(iplot,1:2:18),mPairModeAnaMCSamples(iplot,2:2:18),'Color',[0.8,0.8,0.8]);hold on 
                end
                plot(anaModeCombinedNormalised(1:2:18),anaModeCombinedNormalised(2:2:18),'k','LineWidth',1.2)
                axis equal 
            end
        end
    
        %Mode Triplets 
        for iMode = 1:size(aiModeTriplets,1)
            mPairModeAnaMCSamples = [];
            mPairModeRefMCSamples = [];
            ModeTriplets = aiModeTriplets(iMode,:);
            iiMode1 = ModeTriplets(1);
            iiMode2 = ModeTriplets(2);
            iiMode3 = ModeTriplets(3);
            
            mAnaModeCombined = [afAnalysisModes((ModeTriplets(1)-1)*nSensors+(1:nSensors)),afAnalysisModes((ModeTriplets(3)-1)*nSensors+(1:nSensors)),afAnalysisModes((ModeTriplets(2)-1)*nSensors+(1:nSensors))];
            mRefModeCombined = [afReferenceModes((ModeTriplets(1)-1)*nSensors+(1:nSensors)),afReferenceModes((ModeTriplets(3)-1)*nSensors+(1:nSensors)),afReferenceModes((ModeTriplets(2)-1)*nSensors+(1:nSensors))];
            %Make it symmetrical 
            mAnaCov = triu(cAnaCov{iiMode1}, 0) + triu(cAnaCov{iiMode1}, 1)';
            mRefCov = triu(cRefCov{iiMode1}, 0) + triu(cRefCov{iiMode1}, 1)';
            %Check if one of the matrix is not psd
            if any(eig(mAnaCov)<0)
                [V, D] = eig(mAnaCov);
                D(D < 0) = 0;
                % Reconstruct the matrix
                mAnaCov = V * D * V';
                warning('Cov Matrix was not psd')
            end

            if any(eig(mRefCov)<0)
                [V, D] = eig(mRefCov);
                D(D < 0) = 0;
                % Reconstruct the matrix
                mRefCov = V * D * V';
                warning('Cov Matrix was not psd')
            end

            %Sample
            [cholCovAna,~] = cholcov(mAnaCov);
            [cholCovRef,~] = cholcov(mRefCov);
            if isempty(cmfRandModeRef{iMode})
                mfMCModeRef = randn(nMC,size(cholCovRef,1));
                mfMCModeAna = randn(nMC,size(cholCovAna,1));
                cmfRandModeRef{iMode} = mfMCModeRef;
                cmfRandModeAna{iMode} = mfMCModeAna;
            else
                mfMCModeRef = cmfRandModeRef{iMode};
                mfMCModeAna = cmfRandModeAna{iMode};
            end
            %New Sampling
            mTripletModeAnaMCSamples=mfMCModeAna*cholCovAna+mAnaModeCombined;
            mTripletModeRefMCSamples=mfMCModeRef*cholCovRef+mRefModeCombined;

            %Normalise 
            for iMC = 1:nMC
                afInterpolatedModeAna = normaliseModes(mTripletModeAnaMCSamples(iMC,1:18)')';
                mTripletModeAnaMCSamples(iMC,1:18) = sign(afInterpolatedModeAna*mTripletModeAnaMCSamples(iMC,1:18)') * afInterpolatedModeAna;
                afInterpolatedModeAna = normaliseModes(mTripletModeAnaMCSamples(iMC,19:36)')';
                mTripletModeAnaMCSamples(iMC,19:36) = sign(afInterpolatedModeAna*mTripletModeAnaMCSamples(iMC,19:36)') * afInterpolatedModeAna;
                afInterpolatedModeAna = normaliseModes(mTripletModeAnaMCSamples(iMC,37:54)')';
                mTripletModeAnaMCSamples(iMC,37:54) = sign(afInterpolatedModeAna*mTripletModeAnaMCSamples(iMC,37:54)') * afInterpolatedModeAna;
    
    
                afInterpolatedModeRef = normaliseModes(mTripletModeRefMCSamples(iMC,1:18)')';
                mTripletModeRefMCSamples(iMC,1:18) = sign(afInterpolatedModeRef*mTripletModeRefMCSamples(iMC,1:18)') * afInterpolatedModeRef;
                afInterpolatedModeRef = normaliseModes(mTripletModeRefMCSamples(iMC,19:36)')';
                mTripletModeRefMCSamples(iMC,19:36) = sign(afInterpolatedModeRef*mTripletModeRefMCSamples(iMC,19:36)') * afInterpolatedModeRef;
                afInterpolatedModeRef = normaliseModes(mTripletModeRefMCSamples(iMC,37:54)')';
                mTripletModeRefMCSamples(iMC,37:54) = sign(afInterpolatedModeRef*mTripletModeRefMCSamples(iMC,37:54)') * afInterpolatedModeRef;
            end
            %Sort it in 
            mfModeAnaMCSamples(:,(iiMode1-1)*nSensors+(1:nSensors)) = mTripletModeAnaMCSamples(:,1:nSensors);
            mfModeRefMCSamples(:,(iiMode1-1)*nSensors+(1:nSensors)) = mTripletModeRefMCSamples(:,1:nSensors);
            mfModeAnaMCSamples(:,(iiMode3-1)*nSensors+(1:nSensors)) = mTripletModeAnaMCSamples(:,nSensors+1:2*nSensors);
            mfModeRefMCSamples(:,(iiMode3-1)*nSensors+(1:nSensors)) = mTripletModeRefMCSamples(:,nSensors+1:2*nSensors);
            mfModeAnaMCSamples(:,(iiMode2-1)*nSensors+(1:nSensors)) = mTripletModeAnaMCSamples(:,2*nSensors+1:end);
            mfModeRefMCSamples(:,(iiMode2-1)*nSensors+(1:nSensors)) = mTripletModeRefMCSamples(:,2*nSensors+1:end);
        end
    
        c_mc = {};
        for iMCSample = 1:nMC
            c_mc{iMCSample} = {mfFreqAnaMCSamples(iMCSample,:),mfFreqRefMCSamples(iMCSample,:),...
                mfModeAnaMCSamples(iMCSample,:),mfModeRefMCSamples(iMCSample,:)};
        end

        cSamplingBaseRef = {mfRandFreqRef,cmfRandModeRef};
        cSamplingBaseAna = {mfRandFreqAna,cmfRandModeAna};

    else %In this case only one set is sampled
        %Generate Frequency Samples
        mfFreqRefMCSamples = norminv(mfRandFreqRef, afReferenceFreqs(aiIsnan), afReferenceStds(aiIsnan));
        %Generate Mode Shape Samples
        mfModeRefMCSamples = [];
        %Single Modes 
        for iMode = setdiff(aiModeIndices,aiModeIndices([aiModePairs(:);aiModeTriplets(:)]))
            iiMode = find(aiModeIndices==iMode);
            %Make it symmetrical 
            mRefCov = triu(cRefCov{iiMode}, 0) + triu(cRefCov{iiMode}, 1)';

            % relative Regularisierung
            tol = 1e-12;
            eps = tol * max(diag(mRefCov));
            mRefCov = mRefCov + eps * eye(size(mRefCov));
            cholCovRef= cholcov(mRefCov);
            if isempty(cmfRandModeRef{iMode})
                mfMCModeRef = randn(nMC,size(cholCovRef,1));
                cmfRandModeRef{iMode} = mfMCModeRef;
            else
                mfMCModeRef = cmfRandModeRef{iMode};
            end
            %New Sampling
            mfModeRefMCSamples(:,(iiMode-1)*nSensors+(1:nSensors))=mfMCModeRef*cholCovRef+afReferenceModes((iiMode-1)*nSensors+(1:nSensors));

            %Normalise
            for iMC = 1:nMC
                afInterpolatedModeRef = normaliseModes(mfModeRefMCSamples(iMC,(iiMode-1)*nSensors+(1:nSensors))')';
                mfModeRefMCSamples(iMC,(iiMode-1)*nSensors+(1:nSensors)) = sign(afInterpolatedModeRef*mfModeRefMCSamples(iMC,(iiMode-1)*nSensors+(1:nSensors))') * afInterpolatedModeRef;
            end
        end
        %Mode Pairs (COV für Vektor 1 bei 19:32)
        for iMode = 1:size(aiModePairs,1)
            mPairModeRefMCSamples = [];
            ModePair = aiModePairs(iMode,:);
            iiMode1 = ModePair(1);%find(aiModeIndices==ModePair(1));
            iiMode2 = ModePair(2);%find(aiModeIndices==ModePair(2));
            mRefModeCombined = [afReferenceModes((iiMode1-1)*nSensors+(1:nSensors)),afReferenceModes((iiMode2-1)*nSensors+(1:nSensors))];
            %Make it symmetrical 
            mRefCov = triu(cRefCov{iiMode1}, 0) + triu(cRefCov{iiMode1}, 1)';
            if any(eig(mRefCov)<0)
                [V, D] = eig(mRefCov);
                D(D < 0) = 0;
                % Reconstruct the matrix
                mRefCov = V * D * V';
                warning('Cov Matrix was not psd')
            end

            % relative Regularisierung
            tol = 1e-12;
            eps = tol * max(diag(mRefCov));
            mRefCov = mRefCov + eps * eye(size(mRefCov));
            cholCovRef= cholcov(mRefCov);
            if isempty(cmfRandModeRef{iMode})
                mfMCModeRef = randn(nMC,size(cholCovRef,1));
                cmfRandModeRef{iMode} = mfMCModeRef;
            else
                mfMCModeRef = cmfRandModeRef{iMode};
            end
            %New Sampling
            mPairModeRefMCSamples=mfMCModeRef*cholCovRef+mRefModeCombined;

            %Normalise 
            for iMC = 1:nMC
                afInterpolatedModeRef = normaliseModes(mPairModeRefMCSamples(iMC,1:nSensors)')';
                mPairModeRefMCSamples(iMC,1:nSensors) = sign(afInterpolatedModeRef*mPairModeRefMCSamples(iMC,1:nSensors)') * afInterpolatedModeRef;
                afInterpolatedModeRef = normaliseModes(mPairModeRefMCSamples(iMC,(nSensors+1):(2*nSensors))')';
                mPairModeRefMCSamples(iMC,(nSensors+1):(2*nSensors)) = sign(afInterpolatedModeRef*mPairModeRefMCSamples(iMC,(nSensors+1):(2*nSensors))') * afInterpolatedModeRef;
            end
            %Sort it in
            mfModeRefMCSamples(:,(iiMode2-1)*nSensors+(1:nSensors)) = mPairModeRefMCSamples(:,1:nSensors);
            mfModeRefMCSamples(:,(iiMode1-1)*nSensors+(1:nSensors)) = mPairModeRefMCSamples(:,nSensors+1:end);
        end
    
    
        c_mc = {};
        for iMCSample = 1:nMC
            c_mc{iMCSample} = {mfFreqRefMCSamples(iMCSample,:),mfModeRefMCSamples(iMCSample,:)};
        end
        
        cSamplingBaseRef = {mfRandFreqRef,cmfRandModeRef};
    end
end