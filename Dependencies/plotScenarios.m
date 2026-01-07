function plotScenarios(c_mc,varargin)
    
    if isempty(varargin)
        nSamples = length(c_mc);
        nVariables = length(c_mc{1});
    
        %Both analytical and reference
        if nVariables==4
            afSampledEFsRef = cell2mat(cellfun(@(x) x{2}',c_mc,'UniformOutput',false));
            afSampledEFsAna = cell2mat(cellfun(@(x) x{1}',c_mc,'UniformOutput',false));
            
            figure
            if size(afSampledEFsAna,1)<=4
                tiledlayout(2,2)
            elseif size(afSampledEFsAna,1)<=9
                tiledlayout(3,3)
            elseif size(afSampledEFsAna,1)<=16
                tiledlayout(4,4)
            end
            for iFreq = 1:size(afSampledEFsRef,1)
                nexttile
                cdfplot(afSampledEFsRef(iFreq,:));hold on 
                cdfplot(afSampledEFsAna(iFreq,:));hold on 
                xlabel(['f_',num2str(iFreq)])
                grid on
                legend('Ref','Ana')
            end
            title('Eigenfrequencies')
        
            
            mfSampledMSs = cell2mat(cellfun(@(x) x{3}',c_mc,'UniformOutput',false));
            mfSampledMSsRef = cell2mat(cellfun(@(x) x{4}',c_mc,'UniformOutput',false));
            figure
            for iMC = 1:size(mfSampledMSs,2)
                plot(mfSampledMSs(:,iMC),'Color',[1,0,0,0.3]);hold on 
                plot(mfSampledMSsRef(:,iMC),'Color',[0,1,0,0.3]);hold on 
            end
        else
            afSampledEFsAna = cell2mat(cellfun(@(x) x{1}',c_mc,'UniformOutput',false));
            
            figure
            if size(afSampledEFsAna,1)<=4
                tiledlayout(2,2)
            elseif size(afSampledEFsAna,1)<=9
                tiledlayout(3,3)
            elseif size(afSampledEFsAna,1)<=16
                tiledlayout(4,4)
            end
            for iFreq = 1:size(afSampledEFsAna,1)
                nexttile
                cdfplot(afSampledEFsAna(iFreq,:));hold on 
                xlabel(['f_',num2str(iFreq)])
                grid on
                legend('Ref','Ana')
            end
            title('Eigenfrequencies')
        
            
            mfSampledMSs = cell2mat(cellfun(@(x) x{2}(:),c_mc,'UniformOutput',false));
            figure
            for iMC = 1:size(mfSampledMSs,2)
                plot(mfSampledMSs(:,iMC),'Color',[1,0,0,0.3]);hold on 
            end
        end
    else
        afSampledEFsRef = cell2mat(cellfun(@(x) x{1}',c_mc,'UniformOutput',false));
        afSampledEFsAna = cell2mat(cellfun(@(x) x{1}',varargin{1},'UniformOutput',false));
        
        figure
        if size(afSampledEFsAna,1)<=4
            tiledlayout(2,2)
        elseif size(afSampledEFsAna,1)<=9
            tiledlayout(3,3)
        elseif size(afSampledEFsAna,1)<=16
            tiledlayout(4,4)
        end
        for iFreq = 1:size(afSampledEFsRef,1)
            nexttile
            cdfplot(afSampledEFsRef(iFreq,:));hold on 
            cdfplot(afSampledEFsAna(iFreq,:));hold on 
            xlabel(['f_',num2str(iFreq)])
            grid on
            legend('Ref','Ana')
        end
        title('Eigenfrequencies')
    
        
        mfSampledMSs = cell2mat(cellfun(@(x) x{2},c_mc,'UniformOutput',false));
        mfSampledMSsRef = cell2mat(cellfun(@(x) x{2},varargin{1},'UniformOutput',false));
        figure
        for iMC = 1:size(mfSampledMSs,2)
            plot(mfSampledMSs(:,iMC),'Color',[1,0,0,0.3]);hold on 
            plot(mfSampledMSsRef(:,iMC),'Color',[0,1,0,0.3]);hold on 
        end
    end

