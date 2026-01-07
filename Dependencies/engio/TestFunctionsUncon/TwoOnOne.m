% EngiO - Engineering Optimization framework 
% Copyright C 2020 Institute of Structural Analysis, Leibniz University Hannover 
%
% This program is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by the Free Software Foundation, either version 3 of the License, or at your option any later version.
% 
% This program is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
% 
% You should have received a copy of the GNU General Public License along with this program. If not, see <https://www.gnu.org/licenses/>. 

function y = TwoOnOne(x)
% TWOONONE is a two-objective, unconstrained, 2-dimensional multimodal test
% function.
%   [-2 -2] <= x <= [2 2]
%
% LITERATURE:
%   M. Preuss, B. Naujoks, and G. Rudolph (2006) Pareto set and EMOA
%   behavior for simple multimodal multiobjective functions, Proc. PPSN

if isempty(x)
    y=2;
    return
end

k = 0;
l = 0;
d = 0;
c = 10;

y(1) = x(1)^4 + x(2)^4 - x(1)^2 + x(2)^2 - c*x(1)*x(2) + d*x(1) + 20;
y(2) = (x(1)-k)^2 + (x(2)-l)^2;

end