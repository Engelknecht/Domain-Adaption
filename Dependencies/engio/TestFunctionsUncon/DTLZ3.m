% EngiO - Engineering Optimization framework 
% Copyright C 2020 Institute of Structural Analysis, Leibniz University Hannover 
%
% This program is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by the Free Software Foundation, either version 3 of the License, or at your option any later version.
% 
% This program is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
% 
% You should have received a copy of the GNU General Public License along with this program. If not, see <https://www.gnu.org/licenses/>. 

function y = DTLZ3(x, M)
% DTLZ3 is a M-objective, unconstrained, n-dimensional test function.
%   The Pareto optimal front is at sum(y)=0.5.
%   [0 ... 0] <= x <= [1 ... 1]
%
%   Literature examples usually have n=12 and M=3
%   Usage: @(x) (DTLZ3(x,3))
%
% LITERATURE:
%   K. Deb and L. Thiele and M. Laumanns and E.Zitzler (2001) Scalable Test
%   Problems for Evolutionary Multi-Objective Optimization , TIK-Technical
%   Report No. 112, Institut fuer Technische Informatik und
%   Kommunikationsnetze, ETH Zuerich

if isempty(x)
    y=M;
    return
end

% get number of variables
n = numel(x);

% calculate k and g function
k = n - M + 1;

if k > 0
    g = 100 * (k + sum( (x(M:n) - 0.5).^2 - cos(20*pi*(x(M:n)-0.5)) ) );
else
    g = 0;
end

% calculate objective functions
y(1) = prod( cos(x(:,1:M-1)*pi/2) ,2) .* (1 + g);
for iObjective = 2:M-1
    y(iObjective) = prod( cos(x(1:M-iObjective)*pi/2) ,2) * sin( x(M-iObjective+1)*pi/2 ) * (1 + g);
end
y(M) = sin( x(1)*pi/2 ) * (1 + g);

end