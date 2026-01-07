% EngiO - Engineering Optimization framework 
% Copyright C 2020 Institute of Structural Analysis, Leibniz University Hannover 
%
% This program is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by the Free Software Foundation, either version 3 of the License, or at your option any later version.
% 
% This program is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
% 
% You should have received a copy of the GNU General Public License along with this program. If not, see <https://www.gnu.org/licenses/>. 

% Demonstrates the behavior of several constraint penalty handling methods
clear all;
close all;

% Add folders to path
addpath('OptAlgorithms','TestFunctionsCon', 'PenaltyHandlers','-frozen');

% Set lower and upper bounds for problem
x_lb = [-1.25, -1.25];
x_ub = [1.25 ,  1.25];

% Set optimization problem
prob = @Simionescu;

% Create instance of optimizer
optimizer = Deterministic();

% Settings for optimization run
aOptions = struct('maxEvals', 2000, 'saveStates',false, 'outputStatus',false);
aParams  = struct('nTrack' ,   10);

% Create constraint handler
penalties = {DeathPenalty(prob), ExteriorLinearPenalty(prob, .1), ExteriorQuadraticPenalty(prob, .1), InteriorLogaritmicPenalty(prob, 1e-2), InteriorReciprocalPenalty(prob,1e-3)};

% Loop penalty handlers
for iPen = 1:size(penalties,2)
    pen = penalties{iPen};
    
    % Run optimiser
    [x_opt, y_opt, nEvals, mSamples, vResults] = optimizer.optimize(@pen.eval, [], x_lb, x_ub, aOptions, aParams);
    
    % Evaluate to get constraint value
    objective = prob(x_opt);
    fprintf('%s: x1=%f, x2=%f -> g=%f\n', class(pen), x_opt(1), x_opt(2), objective{2});
    
    % Plot the penalized objective space
    figure
    scatter3(mSamples(:,1), mSamples(:,2), vResults, 'xk');
    title(class(pen));
    xlabel('x_1');
    ylabel('x_2');
    zlabel('f(x)+\Phi(x)');
end

% Remove folders from path
rmpath('OptAlgorithms','TestFunctionsCon', 'PenaltyHandlers');


