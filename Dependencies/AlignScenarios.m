function c_mc = AlignScenarios(c_mc,aiModePairs,afAnalysisModes)    

    %Normalise all, and fix the orientation etc. 
    if length(c_mc{1})==4
        nSensors = length(c_mc{1}{3})/length(c_mc{1}{1});
        aiSensors = [1:nSensors];
        aiModeIndices = [1:length(c_mc{1}{1})];
        aiSingleModes = setdiff(aiModeIndices,aiModePairs(:));
        %Use First Modes as Reference
        if ~exist('afAnalysisModes')
            afAnalysisModes = c_mc{1}{3};
        end
    
        for iSamples = 1:length(c_mc) 
            afModeAnaList = c_mc{iSamples}{3};
            afModeRefList = c_mc{iSamples}{4};
    %         afAnalysisModesSingular = [];
    %         afReferenceModesSingular = []; 
    %         for iModes = 1:length(aiModeIndices)
    %             %Analysis
    %             afModeAna = afModeAnaList((iModes-1)*length(aiSensors)+[1:length(aiSensors)]);
    %             afnormalisedMode=normaliseModes(afModeAna');
    %             afAnalysisModesSingular((iModes-1)*length(aiSensors)+[1:length(aiSensors)]) = sign(afAnalysisModes(((iModes)-1)*length(aiSensors)+[1:length(aiSensors)])*afnormalisedMode)*afnormalisedMode;
    %             %Reference
    %             afModeRef = afModeRefList((iModes-1)*length(aiSensors)+[1:length(aiSensors)]);
    %             afnormalisedMode=normaliseModes(afModeRef');
    %             afReferenceModesSingular((iModes-1)*length(aiSensors)+[1:length(aiSensors)])=sign(afAnalysisModesSingular(((iModes)-1)*length(aiSensors)+[1:length(aiSensors)])*afnormalisedMode)*afnormalisedMode;
    %         end
            %Align them
            [~,afModeRefList,afFreqRef] = AlignModes_fast(afAnalysisModes,afModeRefList,c_mc{1}{2},c_mc{iSamples}{2},aiSingleModes,aiModePairs,length(aiSensors),0.3);
            %Align them
            [~,afAnalysisModesSingular,afFreqAna] = AlignModes_fast(afModeRefList,afModeAnaList,afFreqRef,c_mc{iSamples}{1},aiSingleModes,aiModePairs,length(aiSensors),0.3);
            c_mc{iSamples} = {afFreqAna,afFreqRef,afAnalysisModesSingular,afModeRefList};
    
    %         %Align them
    %         [~,afAnalysisModesSingular,afFreqAna] = AlignModes(afReferenceModesSingular,afAnalysisModesSingular,c_mc{iSamples}{2},c_mc{iSamples}{1},aiSingleModes,aiModePairs,length(aiSensors),0.5);
    %         c_mc{iSamples} = {afFreqAna,c_mc{iSamples}{2},afAnalysisModesSingular,afReferenceModesSingular};
        end
    else
        if min(size(c_mc{1}{2}))==1
            nSensors = length(c_mc{1}{2})/length(c_mc{1}{1});
        else
            nSensors = size(c_mc{1}{2},1);%length(c_mc{1}{2})/length(c_mc{1}{1});
        end
        aiSensors = [1:nSensors];
        aiModeIndices = [1:length(c_mc{1}{1})];
        aiSingleModes = setdiff(aiModeIndices,aiModePairs(:));
        %Use First Modes as Reference
        if ~exist('afAnalysisModes')
            afAnalysisModes = c_mc{1}{2};
        end
        nModes = (numel(aiModePairs)+numel(aiSingleModes));
        for iSamples = 1:length(c_mc) 
            afModeRefList = c_mc{iSamples}{2}(:);
            %Align them
            [~,afModeRefList,afFreqRef] = AlignModes_fast(afAnalysisModes,afModeRefList',[1:nModes],c_mc{iSamples}{1}',aiSingleModes,aiModePairs,length(aiSensors),0.01);
            c_mc{iSamples} = {afFreqRef,reshape(afModeRefList,[length(aiSensors),(numel(aiModePairs)+numel(aiSingleModes))])};
        end

    end
end