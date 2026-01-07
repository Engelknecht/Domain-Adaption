function plotScatterStochastic(mSamples,cmOptimaMC,x_lb,x_ub)
% Creates a two or three dimensional scatter plot for a stochastic 
% multi-objective optimisation process    

    % weighted monte carlo points for all variables
    mfPosteriorPoints = [];
    mfPosteriorWeights = [];
    for iFront = 1:numel(cmOptimaMC)
        mfPosteriorPoints = [mfPosteriorPoints; cmOptimaMC{iFront}];
        mfPosteriorWeights = [mfPosteriorWeights; ones(size(cmOptimaMC{iFront})) / size(cmOptimaMC{iFront},1)];
    end

    %Weight
    mUniquePoints = unique(mfPosteriorPoints,'rows');
    [~,aiLoc] = ismember(mfPosteriorPoints,mUniquePoints,'rows');
    mfWeight = accumarray(aiLoc, mfPosteriorWeights(:,1));

    %Check wheather 3- or 2-dimensional plot 
    if size(mSamples,2)==2
        %2-DimensionalPlot

        scatter(mSamples(:,1), mSamples(:,2), '.k')
        hold on
        scatter(mUniquePoints(:,1),mUniquePoints(:,2),20,mfWeight,'filled')
        if exist('x_lb')
            xlim([x_lb(1),x_ub(1)])
            ylim([x_lb(2),x_ub(2)])
        end
    else
        %3-DimensionalPlot
        scatter3(mSamples(:,1), mSamples(:,2), mSamples(:,3), '.k')
        hold on
        scatter3(mUniquePoints(:, 1), mUniquePoints(:, 2), mUniquePoints(:, 3), 20, mfWeight(:, 1),'filled');
        if exist('x_lb')
            xlim([x_lb(1),x_ub(1)])
            ylim([x_lb(2),x_ub(2)])
            zlim([x_lb(3),x_ub(3)])
        end
    end

end