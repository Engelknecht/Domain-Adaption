function res = Tanaka(x)
%Tanaka is a two variable Problem 
%   [0 0] <= x <= [pi pi]

if isempty(x)
    res={2, 1, 0};
    return
end

y  = [x(1);x(2)];
g(1) = abs(min([x1^2+x2^2-1-0.1*cos(16*atan(x(1)/x(2))),0]));
g(2) = -0.5+max([(x(1)-0.5)^2+(x(2)-0.5)^2,0.5]);

res={y, g}; 
end