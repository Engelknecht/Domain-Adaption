function [normModes, varargout] = normaliseModes(modes, varargin)
    % modes as matrix
    if ~isempty(varargin)
        modeStds = varargin{1};
        warning('Remember to use normaliseModesFast if possible')
    else
        modeStds = modes;
    end
    
    for iMode = 1:size(modes,2)
        alignedModes(:, iMode) = modes(:, iMode) / modes(1, iMode);
        alignedStds(:, iMode) = modeStds(:, iMode) / abs(modes(1, iMode));
        
        normModes(:, iMode) = alignedModes(:, iMode) / norm(alignedModes(:, iMode));
        normStds(:, iMode) = alignedStds(:, iMode) / norm(alignedModes(:, iMode));
    end
    
    if ~isempty(varargin)
        varargout{1} = normStds;
    end
end