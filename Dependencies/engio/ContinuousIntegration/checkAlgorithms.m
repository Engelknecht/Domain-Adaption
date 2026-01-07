% EngiO - Engineering Optimization framework 
% Copyright C 2020 Institute of Structural Analysis, Leibniz University Hannover 
%
% This program is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by the Free Software Foundation, either version 3 of the License, or at your option any later version.
% 
% This program is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
% 
% You should have received a copy of the GNU General Public License along with this program. If not, see <https://www.gnu.org/licenses/>. 

% Add folders to path
addpath('../', '../OptAlgorithms', '../TestFunctionsUncon', '-frozen');

% Set optimization problem
prob = @Sphere;

% Set lower and upper bounds for problem
x_lb = [-pi, -pi];
x_ub = [ 1,  1];

% number of tests before giving up
nTest = 100;

% Settings for optimization run
aOptions = struct('maxEvals', 5000, 'saveStates', false, 'outputStatus', false);

% find all optimizers
algoFiles = dir('../OptAlgorithms');

for iAlgo = 3:numel(algoFiles)
    algoScript = algoFiles(iAlgo).name;
    algoName = algoScript(1:end-2);
    optimizer = eval([algoName, '()']);
    
    fprintf(['checking ', algoName, '...']);
    
    cstrAlgoStrings{iAlgo-2}=algoName;
    vbSuccess(iAlgo-2) = true;
    
    try
        for iTest = 1:nTest
            [x_opt, y_opt] = optimizer.optimize(prob, [], x_lb, x_ub, aOptions, struct());

            if all(abs(x_opt) < 1e-2)
                disp([' success! eps=', num2str(y_opt)])
                break
            end
        end
        
        if iTest==nTest
            disp([' failed to converge! eps=', num2str(y_opt)])
            vbSuccess(iAlgo-2) = false;
        end
        
    catch ME
        vbSuccess(iAlgo-2) = false;
        disp(' failed to run!')
    end

end

if ~ all(vbSuccess)
    error('some algorithm(s) failed')
end
