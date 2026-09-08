function [L, pValue, direction, details] = pageTest(data, group)
% pageTest - Page's test for an ordered trend with repeated measures
%
% Syntax:
%   [L, pValue, direction, details] = pageTest(data, group)
%
% Inputs:
%   data  - nSubjects x nRegions matrix
%   group - nSubjects x nRegions matrix containing group/rank labels
%
% Each subject must have the same group labels across regions.
% Multiple regions may belong to the same group.
%
% The function first averages the regions belonging to each group
% separately for each subject, and then performs Page's test.
%
% The test evaluates either:
%
%       Group 1 < Group 2 < Group 3 < ...
%
% or
%
%       Group 1 > Group 2 > Group 3 > ...
%
% Output:
%   L         - Page's L statistic (increasing direction)
%   pValue    - two-sided p-value
%   direction - 'increasing', 'decreasing', or 'none'
%   details   - additional results
%
% Example:
%   [L,p,dir,details] = pageTest(data,group);

    %% Validate input

    if ~isnumeric(data) || ~ismatrix(data)
        error('data must be a numeric matrix.');
    end

    if ~ismatrix(group)
        error('group must be a matrix.');
    end

    if ~isequal(size(data), size(group))
        error('data and group must have the same dimensions.');
    end

    [nSubjects, nRegions] = size(data);

    %% Check that group labels are identical across subjects

    groupReference = group(1,:);

    if any(any(group ~= groupReference, 2))
        error(['Group labels must be identical across subjects. ' ...
               'Each region should have the same group label for every subject.']);
    end

    %% Get ordered group labels

    groupLevels = unique(groupReference);
    groupLevels = sort(groupLevels);

    k = length(groupLevels);

    if k < 2
        error('At least two groups are required.');
    end

    %% Create subject x group matrix
    %
    % For each subject, average all regions belonging to the same group.

    groupData = NaN(nSubjects, k);

    nRegionsPerGroup = zeros(1,k);

    for j = 1:k

        idx = groupReference == groupLevels(j);

        nRegionsPerGroup(j) = sum(idx);

        groupData(:,j) = mean(data(:,idx), 2, 'omitnan');

    end

    %% Check for missing values

    if any(any(isnan(groupData)))
        error(['Missing values detected after grouping. ' ...
               'Page''s test requires complete data for every subject/group.']);
    end

    %% Rank the groups within each subject

    ranks = zeros(nSubjects,k);

    for i = 1:nSubjects
        ranks(i,:) = tiedrank(groupData(i,:));
    end

    %% Sum ranks for each group

    Rj = sum(ranks,1);

    %% Page's L statistic
    %
    % Larger L = stronger increasing trend

    j = 1:k;

    L = sum(j .* Rj);

    %% Expected value and variance under H0

    meanL = nSubjects * k * (k + 1)^2 / 4;

    varL = nSubjects * k^2 * (k + 1) * (k^2 - 1) / 144;

    %% Increasing trend

    zIncreasing = (L - meanL) / sqrt(varL);

    pIncreasing = 1 - normcdf(zIncreasing);

    %% Decreasing trend
    %
    % Reverse the ordering of the group positions.

    Ldecreasing = sum((k + 1 - j) .* Rj);

    zDecreasing = (Ldecreasing - meanL) / sqrt(varL);

    pDecreasing = 1 - normcdf(zDecreasing);

    %% Two-sided test
    %
    % Test either monotonically increasing OR monotonically decreasing.

    pValue = 2 * min(pIncreasing, pDecreasing);
    pValue = min(pValue, 1);

    %% Determine direction

    if pIncreasing < pDecreasing
        direction = 'increasing';
    elseif pDecreasing < pIncreasing
        direction = 'decreasing';
    else
        direction = 'none';
    end

    %% Store additional information

    details.groupLevels = groupLevels;
    details.groupData = groupData;
    details.nRegionsPerGroup = nRegionsPerGroup;

    details.rankSums = Rj;

    details.L_increasing = L;
    details.L_decreasing = Ldecreasing;

    details.zIncreasing = zIncreasing;
    details.zDecreasing = zDecreasing;

    details.pIncreasing = pIncreasing;
    details.pDecreasing = pDecreasing;

    details.nSubjects = nSubjects;
    details.nGroups = k;

    %% Display results

    fprintf('\nPage''s test\n');
    fprintf('-----------\n');
    fprintf('Subjects: %d\n', nSubjects);
    fprintf('Groups:   %d\n', k);

    fprintf('\nRegions per group:\n');
    for j = 1:k
        fprintf('  Group %g: %d regions\n', ...
            groupLevels(j), nRegionsPerGroup(j));
    end

    fprintf('\nL statistic: %.4f\n', L);
    fprintf('z (increasing): %.4f\n', zIncreasing);
    fprintf('z (decreasing): %.4f\n', zDecreasing);

    fprintf('\np (increasing): %.6g\n', pIncreasing);
    fprintf('p (decreasing): %.6g\n', pDecreasing);
    fprintf('p (two-sided): %.6g\n', pValue);

    fprintf('\nDirection: %s\n', direction);

end

