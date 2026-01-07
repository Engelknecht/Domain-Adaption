function strCR = textprogressbar(i,maxvalue,strCR,cTitle)

    if ~ischar(cTitle)
        strCR = 0;
        fprintf('\n');
    else
	barLength = 30;
        percent = round(min([i/maxvalue*100,100]));
	nFilled = round(barLength*min([i/maxvalue,1]));
        
	barStr = [repmat('■',1,nFilled), repmat('□',1,barLength-nFilled)];
	toPrint = sprintf(['Progress ',cTitle,': %s %3d%%'], barStr, percent);
        
        % delete previous
        if strCR > 0
            fprintf(repmat('\b',1,strCR));
        end
        fprintf('%s',toPrint);
        strCR = length(toPrint);
    end

end