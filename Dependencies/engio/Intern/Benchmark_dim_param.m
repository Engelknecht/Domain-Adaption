% EngiO - Engineering Optimization framework 
% Copyright C 2020 Institute of Structural Analysis, Leibniz University Hannover 
%
% This program is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by the Free Software Foundation, either version 3 of the License, or at your option any later version.
% 
% This program is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
% 
% You should have received a copy of the GNU General Public License along with this program. If not, see <https://www.gnu.org/licenses/>. 

clear 
close all
addpath('OptAlgorithms','TestFunctionsUncon');

% vector with dimensions
vDimensions=[2,3,4,5,6,7,8,9,10];

% runs per dimension 
nRun=100;

% options
aOptions=struct('maxEvals',1000,...
    'outputStatus',false);

% create optimizer objects
aSettings = {
    struct('opt', ParticleSwarm(),    'vParam', unique(round(logspace(0,log10(150),30))), 'strParam', 'popSize'), ...
    struct('opt', Genetic(), 'vParam', unique(round(logspace(log10(3),log10(200),35))), 'strParam', 'popSize'), ...
    struct('opt', Deterministic(),    'vParam', unique(round(logspace(0,log10( 50),20))), 'strParam', 'nTrack'), ...
    struct('opt', Random(),     'vParam', [0], 'strParam', 'none'), ...
    struct('opt', Grid(),       'vParam', [0], 'strParam', 'none'), ...
    };

% random seed 
seed=1;
% default seed
rng(seed); 

% boundary shift
lb=-2;
ub=2;
b_scatter=0.1;
lb_min=lb-0.5.*b_scatter.*(ub-lb);
a_lb=lb_min+b_scatter.*(ub-lb).*rand(nRun,max(vDimensions));
a_ub=(ub-lb)+a_lb;

% plot
fig1=figure('Name','Dimension Benchmark');
ax=axes;
fig1.CurrentAxes.XLabel.String='Dimension';
fig1.CurrentAxes.XLimMode='manual';
fig1.CurrentAxes.XLim=[0 max(vDimensions)];
fig1.CurrentAxes.XTick=[0:1:max(vDimensions)];
fig1.CurrentAxes.YLabel.String='Error';
fig1.CurrentAxes.YScale='log';
hold on

fprintf('-------------------------------------------------------------\n');
fprintf(' Dimension Benchmark\n');
fprintf('-------------------------------------------------------------\n');

% problem
problem=struct(...
    'name', 'rosenbrock',...
    'fun', @Rosenbrock,...
    'vartype', [],...
    'x_lb', [],...
    'x_ub', [], ...
    'minObjective', 0.0);

    fprintf('-------------------------------------------------------------\n');
    fprintf('Optimisation Problem:\t %s\n', problem.name);
    fprintf('Number of Dimensions:\t %i\n', numel(vDimensions));
    fprintf('Number of Algorithms:\t %i\n', size(aSettings,2));
    %fprintf('Number of Parameters: \t%i\n', size(aParams,2)); 
    fprintf('Number of Runs: \t\t%i\n', nRun);  
    fprintf('-------------------------------------------------------------\n');

% loop dimensions
for iDimension=1:numel(vDimensions)

    dimension=uint16(vDimensions(iDimension));

    fprintf('-------------------------------------------------------------\n');
    fprintf('Dimension:\t %.0f\n',dimension)

    % loop optimizer
    for iOptim=1:size(aSettings,2)

            strOptim=class(aSettings{iOptim}.opt);
%             strLegend{iOptim}=strOptim;

            fprintf('-------------------------------------------------------------\n');
            fprintf('Optimiser:\t %s\n',strOptim);


        % loop parameter
        strParam = aSettings{iOptim}.strParam;
        nChars = 0;
        
        for iParam=1:size(aSettings{iOptim}.vParam,2)
            aParams = struct(strParam, aSettings{iOptim}.vParam(iParam) );
            
            fprintf(repmat('\b', 1, nChars));
            
            nChars = fprintf('Parameter:\t %i: \t %s \t= %i', iParam, strParam, aSettings{iOptim}.vParam(iParam));
            
            % default seed
            rng(seed);    

            % delta epsilon objective per run
            vepsObjective=NaN(1,nRun);    

            % loop runs
            for iRun=1:nRun    

                % boundaries according to dimensions
                problem.x_lb=a_lb(iRun,1:dimension);
                problem.x_ub=a_ub(iRun,1:dimension);

                % run optimization
                [x_best,f_best,numEvals,mSamples,vResults]...
                    =aSettings{iOptim}.opt.optimize(problem.fun,problem.vartype,...
                    problem.x_lb,problem.x_ub,aOptions,aParams);

%                 fprintf('%i\t\t%d\t\t%f\n',iRun,numEvals,f_best);
                epsObjective=abs(problem.minObjective-f_best);
                vepsObjective(1,iRun)=epsObjective;

                % plot results        
                ax.ColorOrderIndex=iOptim;
                plot(vDimensions(iDimension),epsObjective,'*','DisplayName',strOptim);
                hold on

                % store in cell array
                ceps{iDimension,iOptim}{iParam}=vepsObjective; 

            end % runs
          
        end % params
        fprintf('\n');
        
    end % optims

end % dims

% save('ceps.mat','ceps');
save('BenchmarkWorkspace.mat');
%% generate plots

% plot params - dimensions for each algorithm
for iOptim=1:size(aSettings,2)
    
    fprintf('Optimierer %f\n',iOptim);
    for iDimension=1:numel(vDimensions)
        for iParam=1:size(ceps{iDimension,iOptim},2)
            % averaged error in nRuns
            vepsMean(iParam)=mean(abs(ceps{iDimension,iOptim}{iParam})); % (1 x params)
        end

        % normalized averaged error
        vepsMeanNorm=log10(vepsMean); % (1 x params)
        vepsMeanNorm=1./(max(vepsMeanNorm)-min(vepsMeanNorm)).*(vepsMeanNorm-min(vepsMeanNorm));
        mepsMeanNorm(iDimension,:)=vepsMeanNorm;
        cepsMeanNorm{iDimension,iOptim}=vepsMeanNorm;
        
        % averaged error in nRuns
        cepsMean{iDimension,iOptim}=vepsMean;
        
        % best parameter
        [mepsMeanBestParams(iDimension,iOptim),iBestParam]=min(cepsMean{iDimension,iOptim});
        % standard deviation for best parameter
        mepsStdBestParams(iDimension,iOptim) = std(ceps{iDimension,iOptim}{iBestParam});
        meps95BestParams(iDimension,iOptim)=prctile(ceps{iDimension,iOptim}{iBestParam},95);
        meps5BestParams(iDimension,iOptim)=prctile(ceps{iDimension,iOptim}{iBestParam},5);
        mepsMedianBestParams(iDimension,iOptim)=prctile(ceps{iDimension,iOptim}{iBestParam},50);
        
        mBestParam(iDimension,iOptim) = iBestParam;
             
        
        fprintf('%s N=%d %s=%d\n', class(aSettings{iOptim}.opt), vDimensions(iDimension), aSettings{iOptim}.strParam, aSettings{iOptim}.vParam(iBestParam));
    end
    
    fig2=figure('Name',class(aSettings{iOptim}.opt));
    imagesc(flipud(mepsMeanNorm));
    ax2=get(fig2,'CurrentAxes');
    ax2.YLabel.String='Dimension';
    ax2.YTick=[1:numel(vDimensions)];
    ax2.YTickLabel=fliplr(vDimensions);

    if numel(aSettings{iOptim}.vParam) == 1
        ax2.XLabel.String='';
        strLabel='';
    else
        ax2.XLabel.String=aSettings{iOptim}.strParam;
        for j=1:size(ceps{1,iOptim},2)
            strLabel{j}=aSettings{iOptim}.vParam(j);
        end
    end

    ax2.XTick=[1:1:size(ceps{1,iOptim},2)];

    ax2.XTickLabel=strLabel;

    c=colorbar;
    c.Ticks=[0 1];
    c.TickLabels={'good','poor'};

    clearvars 'mepsMeanNorm' 'cepsMeanNorm' 'vepsMean'
end

% plot dimension - error (mean)
fig3=figure('Name','dimension - error');
subplot(1,2,1);
col = hsv(size(aSettings,2));

for iOptim=1:size(aSettings,2)
    plot(vDimensions(:),mepsMeanBestParams(:,iOptim),'-*','DisplayName', strcat(class(aSettings{iOptim}.opt), ' mean'), 'color', col(iOptim,:) );
    hold on
    ax3=get(fig3,'CurrentAxes');
    ax3.ColorOrderIndex=iOptim;
%     plot(vDimensions(:),mepsMeanBestParams(:,iOptim) + mepsStdBestParams(:,iOptim) ,'--','DisplayName', strcat(class(aSettings{iOptim}.opt), ' mean + std'), 'color', col(iOptim,:) );
end

title('Mean');
ax3=get(fig3,'CurrentAxes');
ax3.XLimMode='manual';
ax3.XLim=[0 max(vDimensions)];
ax3.XTick=[0:1:max(vDimensions)];
ax3.YScale='log';
ax3.XLabel.String='Dimension';
ax3.YLabel.String='Error';
legend('show','Location','southeast');

% plot dimension - error (median and percentile)
% fig4=figure('Name','dimension - error mean');
subplot(1,2,2);
fig4=fig3;
col = hsv(size(aSettings,2));

for iOptim=1:size(aSettings,2)
    plot(vDimensions(:),mepsMedianBestParams(:,iOptim),'-*','DisplayName', strcat(class(aSettings{iOptim}.opt), ' median'), 'color', col(iOptim,:) );
    hold on
    ax3=get(fig4,'CurrentAxes');
    ax3.ColorOrderIndex=iOptim;
    plot(vDimensions(:),meps95BestParams(:,iOptim) ,'--','DisplayName', strcat(class(aSettings{iOptim}.opt), ' 95 percentil'), 'color', col(iOptim,:) );
    plot(vDimensions(:),meps5BestParams(:,iOptim) ,'--','DisplayName', strcat(class(aSettings{iOptim}.opt), ' 5 percentil'), 'color', col(iOptim,:) );
end

title('Median and Percentiles');
ax3=get(fig4,'CurrentAxes');
ax3.XLimMode='manual';
ax3.XLim=[0 max(vDimensions)];
ax3.XTick=[0:1:max(vDimensions)];
ax3.YScale='log';
ax3.XLabel.String='Dimension';
ax3.YLabel.String='Error';
% legend('show','Location','northwest');

rmpath('OptAlgorithms','TestFunctionsUncon')