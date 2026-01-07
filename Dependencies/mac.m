function [MAC] = mac(X,Y)
    % mac calculates the MAC matrix from either one or two input matrices.
    %
    % Input: 
    % - X (matrix of complex doubles or structure)  
    %   Modal matrix X or MP structure
    % - Y (matrix of complex doubles or structure)  
    %   Modal matrix Y or MP structure(optional)
    %
    % OUPUT:
    % - mac (matrix of doubles)
    %    A correlation coefficient for modal vector analysis. 
    %    Allemang, Randall J.; Brown, David L. (1982):
    %    In: Proceedings of the 1st International Modal Analysis Conference,
    %   Orlando: Union College Press 1, S. 110–116.
    %
    % See also comac.
    
% check input arguments --------------------------------------------------------

    if     nargin==0
      error('At least one input matrix is needed.')
    elseif nargin==1
      Y     = X;
    end
    if isstruct(X)
        X=X.modmat;
    end
    if isstruct(Y)
        Y=Y.modmat;
    end
    [m,~] = size(X);
    [r,~] = size(Y);
    if m~=r
      error('Inner matrix dimensions must agree.')
    end



    if ~isreal(X) && isreal(Y) % X is complex
       MAC     = diag(diag(real(X'*X))) \ abs((X'*Y)).^2 / diag(diag(Y'*Y));
    elseif ~isreal(Y) && isreal(X) % Y is complex
       MAC     = diag(diag(X'*X)) \ abs((X'*Y)).^2 / diag(diag(real(Y'*Y)));
    elseif ~isreal(Y) && ~isreal(X) % Y and X are complex
       MAC     = diag(diag(real(X'*X))) \ abs((X'*Y)).^2 / diag(diag(real(Y'*Y)));
    else % both real 
       MAC     = diag(diag(X'*X)) \ (X'*Y).^2 / diag(diag(Y'*Y));
    end
end
