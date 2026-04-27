%This MATLAB code quantifies the impacts of flash drought events on vegetation productivity in the Yangtze River basin, using NDVI as a proxy.
%It accounts for both pre- and post-drought lag effects. The analysis includes preprocessing NDVI and soil moisture
%data, identifying drought periods, adjusting NDVI using climatological baselines, and calculating drought-induced NDVI anomalies.
clc
clear

%Load input data for Yangtze River basin
%load('Yangtze_NDVI_clim_mean.mat');         % Climatological mean NDVI for each calendar pentad (1982-2022)
%load('Yangtze_NDVI_clim_std.mat');          % Climatological standard deviation of NDVI for each calendar pentad (1982-2022)
%load('Yangtze_NDVI_pentad_1982_2022.mat');  % Pentad NDVI data (5-day means) from 1982-2022
%load('Yangtze_drought_onset.mat');          % Drought onset timing derived from ERA5 soil moisture percentiles
%load('Yangtze_drought_recovery.mat');       % Drought recovery timing derived from ERA5 soil moisture percentiles
%load('Yangtze_NDVI_trend_no_drought.mat');  % Vegetation trend results excluding drought impacts (Spline curve fitting)

% Initialize dimensions
SizeEvents = size(Yangtze_drought_recovery);
numDroughtEvents = SizeEvents(1,3);

% Initialize output variables
lagPrePeriod  = zeros(720, 360, numDroughtEvents);  % Pre-drought lag period
lagPostPeriod = zeros(720, 360, numDroughtEvents);  % Post-drought lag period
FD_NDVI_withlag    = zeros(720, 360, numDroughtEvents);  % FD impact on NDVI with lag effects
FD_NDVI_pr_withlag = zeros(720, 360, numDroughtEvents);  % FD impact percentage with lag effects
FD_NDVI_nolag      = zeros(720, 360, numDroughtEvents);  % FD impact on NDVI without lag effects
NDVI_before_drought_withlag = zeros(720, 360, numDroughtEvents);  % NDVI values before drought (with lag)
NDVI_after_drought_withlag  = zeros(720, 360, numDroughtEvents);  % NDVI values after drought (with lag)

% Load Yangtze basin land mask
%load('Yangtze_basin_mask.mat');

% Identify all valid land grid cells within the Yangtze basin
[landRows, landCols] = find(Yangtze_land_mask == 1);
numLandCells = size(landRows);
totalLandCells = numLandCells(1,1);

for cellIdx = 1:totalLandCells   % Main loop over all land grid cells in the Yangtze basin
    currentLon = landRows(cellIdx,1);
    currentLat = landCols(cellIdx,1);

    % Get drought onset times for this grid cell
    droughtOnsetTimes = Yangtze_drought_onset(currentLon, currentLat, :);
    numDroughts = size(droughtOnsetTimes);
    numDroughts = numDroughts(1,3);
    onsetTimes = zeros(numDroughts,1);
    for droughtIdx = 1:numDroughts
        onsetTimes(droughtIdx,1) = droughtOnsetTimes(1,1,droughtIdx);
    end

    % Find all droughts that occurred at this location
    [validDroughts, ~] = find(onsetTimes > 0);
    numValidDroughts = size(validDroughts);
    numValidDroughts = numValidDroughts(1,1);

    for ivi = 1:numValidDroughts   % Loop over each drought event
        droughtIdx = validDroughts(ivi,1);
        droughtStart = Yangtze_drought_onset(currentLon, currentLat, droughtIdx);   % Drought start time
        droughtEnd   = Yangtze_drought_recovery(currentLon, currentLat, droughtIdx); % Drought end time

        % Extract NDVI during drought period
        ndviDuringDrought = Yangtze_NDVI_pentad(currentLon, currentLat, droughtStart:droughtEnd);

        % Calculate year for the drought period
        yearOfDrought = floor(droughtStart/73);
        baseDay = yearOfDrought * 73;
        startDayOfYear = droughtStart - baseDay;
        yearOfRecovery = floor(droughtEnd/73);
        baseDayRecovery = yearOfRecovery * 73;
        endDayOfYear = droughtEnd - baseDayRecovery;
        currentYear = yearOfDrought + 1;

        % Adjust day of year if needed
        if endDayOfYear < startDayOfYear
            endDayOfYear = 73;
        end
        if startDayOfYear == 0
            startDayOfYear = 1;
        end

        % Prepare historical NDVI data for this period across all years
        numDroughtDays = endDayOfYear - startDayOfYear + 1;
        historicalNdvi = zeros(numDroughtDays, 41);
        for year = 1:41
            yearStart = (year-1)*73 + 1;
            yearEnd   = year*73;
            fullYearData = Yangtze_NDVI_pentad(currentLon, currentLat, yearStart:yearEnd);
            for pentad = 1:73
                historicalNdvi(pentad, year) = fullYearData(1,1,pentad);
            end
        end

        % Calculate NDVI anomaly during drought
        ndviAnomaly = zeros(numDroughtDays, 1);
        for pentadIdx = startDayOfYear:endDayOfYear
            historicalValues = historicalNdvi(pentadIdx, :)';
            yearsVector = (1:41)';
            [mjj, njj] = find(isnan(historicalValues));
            kkz = isempty(mjj);
            kkz = double(kkz);
            if kkz == 1
                wo = 1;
            else
                historicalValues(mjj,:) = [];
                yearsVector(mjj,:) = [];
            end
            hjdsj = size(historicalValues);
            numValidYears = hjdsj(1,1);
            if numValidYears <= 1
                ndviAnomaly(hhgh,1) = NaN;
            else
                fyyt = fit(yearsVector, historicalValues, 'smoothingspline', 'SmoothingParam', 0.4);
                hhgh = pentadIdx - startDayOfYear + 1;
                ndviAnomaly(hhgh,1) = ndviDuringDrought(1,1,hhgh) - fyyt(currentYear);
                clear fyyt
            end
        end

        count = 0;
        for i = length(ndviAnomaly):-1:1
            if ndviAnomaly(i) <= 0
                count = count + 1;
            else
                break;
            end
        end
        lagPrePeriod(currentLon, currentLat, droughtIdx) = droughtEnd - count + 1;
        clear count

        % Determine pre-drought lag period
        FDE1 = droughtEnd + 1;
        NDVI3 = Yangtze_NDVI_pentad(currentLon, currentLat, FDE1:2993);
        NDVI4 = Yangtze_NDVI_pentad(currentLon, currentLat, droughtEnd:2992);
        NDVI5 = NDVI3 - NDVI4;
        count = 0;
        for i = 1:length(NDVI5)
            if NDVI5(i) <= 0
                count = count + 1;
            else
                break;
            end
        end
        lagPostPeriod(currentLon, currentLat, droughtIdx) = droughtEnd + count;
        clear count

        % Determine post-drought lag period
        historicalNdvi = zeros(numDroughtDays, 41);
        for year = 1:41
            yearStart = (year-1)*73 + 1;
            yearEnd   = year*73;
            fullYearData = Yangtze_NDVI_pentad(currentLon, currentLat, yearStart:yearEnd);
            for pentad = 1:73
                historicalNdvi(pentad, year) = fullYearData(1,1,pentad);
            end
        end

        % Calculate NDVI anomaly during drought
        ndviAnomaly = zeros(73,1);
        for pentadIdx = 1:73
            historicalValues = historicalNdvi(pentadIdx, :)';
            yearsVector = (1:41)';
            % Remove NaN values
            nanIndices = find(isnan(historicalValues));
            if ~isempty(nanIndices)
                historicalValues(nanIndices) = [];
                yearsVector(nanIndices) = [];
            end
            numValidYears = size(historicalValues, 1);

            if numValidYears <= 1
                ndviAnomaly(pentadIdx,1) = NaN;
            else
                fyyt = fit(yearsVector, historicalValues, 'smoothingspline', 'SmoothingParam', 0.4);
                ndviAnomaly(pentadIdx,1) = fyyt(currentYear);
                clear fyyt
            end
        end

        % Calculate NDVI impact without considering lag effects
        ndviDuringDrought = Yangtze_NDVI_pentad(currentLon, currentLat, droughtStart:droughtEnd);
        droughtDuration = droughtEnd - droughtStart + 1;
        observedNDVI = zeros(droughtDuration, 1);
        for day = 1:droughtDuration
            observedNDVI(day,1) = ndviDuringDrought(1,1,day);
        end
        expectedNDVI = Yangtze_NDVI_trend_no_drought(currentLon, currentLat, droughtStart:droughtEnd);
        expectedNDVI = reshape(expectedNDVI, [], 1);
        NDVIAnomaly = expectedNDVI - observedNDVI;
        NDVIAnomaly(NDVIAnomaly > 0) = 0;
        NDVIAnomaly(isnan(NDVIAnomaly)) = 0;
        if isempty(NDVIAnomaly)
            meanImpact = 0;
        else
            meanImpact = mean(NDVIAnomaly);
        end

        FD_NDVI_nolag(currentLon, currentLat, droughtIdx) = meanImpact;

        % Calculate NDVI impact considering lag effects
        lagStart = lagPrePeriod(currentLon, currentLat, droughtIdx);
        lagEnd   = lagPostPeriod(currentLon, currentLat, droughtIdx);
        NDVIDuringRecovery = Yangtze_NDVI_pentad(currentLon, currentLat, lagStart:lagEnd);
        recoveryPeriodLength = lagEnd - lagStart + 1;
        recoveryNDVIValues = zeros(recoveryPeriodLength,1);
        for day = 1:recoveryPeriodLength
            recoveryNDVIValues(day,1) = NDVIDuringRecovery(1,1,day);
        end
        meanObservedNDVI = nanmean(recoveryNDVIValues);
        NDVI_after_drought_withlag(currentLon, currentLat, droughtIdx) = meanObservedNDVI;

        expectedNDVI = zeros(recoveryPeriodLength, 1);
        for dayIdx = lagStart:lagEnd
            datayear = dayIdx ./ 73;
            datayear = fix(datayear);
            lengthyear = datayear .* 73;
            dayOfYear = dayIdx - lengthyear;
            DayIdxNDVI = dayIdx - lagStart + 1;
            if dayOfYear == 0
                dayOfYear = 73;
            end
            expectedNDVI(DayIdxNDVI,1) = ndviAnomaly(dayOfYear,1);
        end

        % Calculate impact with lag effects
        NDVI_historical_level = nanmean(expectedNDVI);
        NDVI_before_drought_withlag(currentLon, currentLat, droughtIdx) = NDVI_historical_level;
        data_NDVI_loss = meanObservedNDVI - NDVI_historical_level;
        FD_NDVI_withlag(currentLon, currentLat, droughtIdx) = data_NDVI_loss;

        % Calculate percentage impact
        FD_NDVI_pr_withlag(currentLon, currentLat, droughtIdx) = data_NDVI_loss ./ NDVI_historical_level .* 100;
    end
end

% Save results for the Yangtze basin
save('Yangtze_lagPrePeriod.mat', 'lagPrePeriod');
save('Yangtze_lagPostPeriod.mat', 'lagPostPeriod');
save('Yangtze_FD_NDVI_withlag.mat', 'FD_NDVI_withlag');
save('Yangtze_FD_NDVI_pr_withlag.mat', 'FD_NDVI_pr_withlag');
save('Yangtze_FD_NDVI_nolag.mat', 'FD_NDVI_nolag');
save('Yangtze_NDVI_before_drought_withlag.mat', 'NDVI_before_drought_withlag');
save('Yangtze_NDVI_after_drought_withlag.mat', 'NDVI_after_drought_withlag');