% EngiO - Engineering Optimization framework 
% Copyright C 2020 Institute of Structural Analysis, Leibniz University Hannover 
%
% This program is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by the Free Software Foundation, either version 3 of the License, or at your option any later version.
% 
% This program is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
% 
% You should have received a copy of the GNU General Public License along with this program. If not, see <https://www.gnu.org/licenses/>. 

close all
clear
addpath('OptAlgorithms','TestFunctionsUncon','-frozen')

% vector with dimensions to check
vDimensions=[1,2,3,4,5,10];

% vector with runs per dimension 
nRun=100;

% boundary shift
lb_min=-3;
lb_max=-2;
lb_Shift=(lb_max-lb_min)./(nRun-1);
a_lb=[lb_min:lb_Shift:lb_max];
ub_min=2;
ub_max=3;
ub_Shift=(ub_max-ub_min)./(nRun-1);
a_ub=[ub_min:ub_Shift:ub_max];

% problem
problem= struct('name', 'rosenbrock', 'fun', @Rosenbrock, 'vartype', [],  'x_lb', [], 'x_ub', [], 'minObjective', 0.0);

% options
aOptions = struct('maxEvals',100,...
    'outputStatus',false);

% random seed
seed=1;

% -------------------------------------------------------------------------
fprintf('\n');
fprintf('-- PROBLEM: %s --\n', problem.name);
fprintf('-- DIMENSIONS: %i --\n', numel(vDimensions));
fprintf('-- RUNS: %i --\n', nRun);
fprintf('\n'); 

fig=figure('Name','Dimension Benchmark');
ax=axes;
fig.CurrentAxes.XLabel.String='Dimension';
fig.CurrentAxes.XLimMode='manual';
fig.CurrentAxes.XLim=[0 max(vDimensions)];
fig.CurrentAxes.XTick=[0:1:max(vDimensions)];
fig.CurrentAxes.YLabel.String='Error';
fig.CurrentAxes.YScale='log';
hold on

% loop dimensions
for iDimensions=1:numel(vDimensions)
    
    dimension=uint16(vDimensions(iDimensions));
    
    fprintf('OPTIMIZER\tEVALS\tRESIDUUM\n')
    
    % create optimizer objects
    vOptims = {Random(), Genetic(), Deterministic()};
    
%     [X,Y] = meshgrid(problem.x_lb(1):.01*(problem.x_ub(1) - problem.x_lb(1)):problem.x_ub(1),...
%             problem.x_lb(2):.01*(problem.x_ub(2) - problem.x_lb(2)):problem.x_ub(2));
% 
%     Z = zeros(size(X,1),size(X,2));
% 
%     if length(aProblems{iProblem}.x_lb)==2
%     for i = 1:size(X,1)
%         for j = 1:size(X,2)
%             x = [X(1,i),Y(j,1)];
%             Z(j,i) = problem.fun(x);
%         end
%     end
%         
%         figure
%     end

    numOptim=0;
    
    % loop optimizer
    for optim = vOptims
        
        strOptim = class(optim{1});
        strLegend{numOptim+1} = strOptim; 

        
        % default seed
        rng(seed);
        
        % delta epsilon objective per run
        vepsObjective=NaN(1,nRun);
        
        % loop runs
        for iRun=1:nRun
        
            % boundaries according to dimensions
            problem.x_lb=ones(1,dimension).*a_lb(iRun);
            problem.x_ub=ones(1,dimension).*a_ub(iRun);

            % run optimization
            [result, bestObjectiveValue, nEvals, searchset, vResults] = optim{1}.optimize(problem.fun, problem.vartype, problem.x_lb, problem.x_ub, aOptions);
            
            % evaluate objective function
            fObjective = problem.fun(result(1,:));
            fprintf('%s\t%d\t%f\n', strOptim, nEvals, fObjective)
            epsObjective=abs(problem.minObjective-fObjective);
            vepsObjective(1,iRun)=epsObjective;

        end
        
%        % save runs
%        strfilename=[problem.name,'_',strOptim,'_Dim_',num2str(dimension)];
%        save([strfilename,'.mat'],'vepsObjective');
                
        % average delta epsilon and standard deviation
        epsObjectiveMean=sum(vepsObjective)./nRun;
        epsObjectiveStd=std(vepsObjective);
        
        fprintf('OPTIMIZER\t\tDIM\tERROR\n');
        fprintf('%s\t%d\t%f\n', strOptim, dimension, epsObjectiveMean)
        fprintf('\n')
        
        % save array with averaged delta between result and min
        aepsMean(numOptim+1,iDimensions)=epsObjectiveMean;
		aepsStd(numOptim+1,iDimensions)=epsObjectiveStd;
		aeps(numOptim+1,iDimensions,1:nRun)=vepsObjective;
        
        % plot results        
        ax.ColorOrderIndex=numOptim+1;
        plot(vDimensions(1:iDimensions),aepsMean(numOptim+1,1:iDimensions),'*','DisplayName',strOptim);
        hold on 
      
        numOptim=numOptim+1;
        
        
    end
end

legend('show','String',strLegend,'Location','northwest')

% plot results
for i=1:numel(vOptims)
    ax.ColorOrderIndex=i;
    plot(vDimensions(1:end),aepsMean(i,1:end),'-*','DisplayName',strLegend{i});
    hold on
end
legend('show','String',strLegend,'Location','northwest')

rmpath('OptAlgorithms','TestFunctionsUncon')