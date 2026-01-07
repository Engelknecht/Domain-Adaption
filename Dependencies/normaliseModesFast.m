function mfModes = normaliseModesFast(mfModes,nSensors,varargin)
    %Same as normaliseModes but Faster
    %ModeShapes should be standing vectors in the matrix
    if isempty(nSensors)
        %One Data Set with the vector in the columns
        afNormaliseMode = mfModes./(vecnorm(mfModes));
        if isempty(varargin)
            mfModes = diag(sign(afNormaliseMode'*mfModes))' .* afNormaliseMode;
        else
            mfModes = diag(sign(afNormaliseMode'*varargin{1}))' .* afNormaliseMode;
        end
    else
        if min(size(mfModes))==1
            %One Data Set with just one long vector
            mfModes = reshape(mfModes,[nSensors,length(mfModes)/nSensors]);
            afNormaliseMode = mfModes./(vecnorm(mfModes));
            if isempty(varargin)
                mfModes = diag(sign(afNormaliseMode'*mfModes))' .* afNormaliseMode;
            else
                mfModes = diag(sign(afNormaliseMode'*reshape(varargin{1},[nSensors,length(varargin{1})/nSensors])))' .* afNormaliseMode;
            end
            mfModes = mfModes(:)';
        else
            %Multiple Data Sets simultaniously
            mfModes = reshape(mfModes',[nSensors,size(mfModes,2)/nSensors,size(mfModes,1)]);
            mfNormaliseMode = mfModes./(vecnorm(mfModes));
            if isempty(varargin)
                miiIndices = sign(pagemtimes(permute(mfNormaliseMode,[2,1,3]),mfModes));
                miDiagIndices = zeros([size(mfNormaliseMode,1),size(miiIndices,1),size(mfModes,3)]);
                for iDiag = 1:size(miDiagIndices,2)
                    miDiagIndices(1:size(mfNormaliseMode,1),iDiag,:) = miiIndices(iDiag,iDiag,:).*ones([1,size(mfNormaliseMode,1)]);
                end
                mfModes = miDiagIndices .* mfNormaliseMode;
            else
                miiIndices = sign(pagemtimes(permute(mfNormaliseMode,[2,1,3]),reshape(varargin{1},[nSensors,length(varargin{1})/nSensors])));
                miDiagIndices = zeros([size(mfNormaliseMode,1),size(miiIndices,1),size(mfModes,3)]);
                for iDiag = 1:size(miDiagIndices,2)
                    miDiagIndices(1:size(mfNormaliseMode,1),iDiag,:) = miiIndices(iDiag,iDiag,:).*ones([1,size(mfNormaliseMode,1)]);
                end
                mfModes = miDiagIndices .* mfNormaliseMode;
            end
            mfModes = reshape(permute(mfModes,[3,1,2]),[size(mfModes,3),nSensors*size(mfModes,2)]);            
        end
    end
end

