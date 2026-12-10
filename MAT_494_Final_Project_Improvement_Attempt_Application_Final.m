%% Arturo Delgado's MAT 494 Final Project
% Improved Attempt Algorithm Application - HDC2021
%
% Applies the improved reconstruction method consistently to 
% one sample across all HDC2021 blur steps.

clear;
clc;
close all;

rng(1);

fprintf('========================================\n');
fprintf('IMPROVED ATTEMPT ALGORITHM APPLICATION\n');
fprintf('HDC2021 SELECTED STEPS\n');
fprintf('========================================\n\n');

%% User-defined test settings

% Select HDC blur categories to test
% Examples:
%   selectedSteps = 0:19;          % all steps
%   selectedSteps = [0 2 6 12 19]; % selected steps
%   selectedSteps = 6;             % one step
selectedSteps = 4;

% Define sample number used for all blur categories
% Valid HDC2021 samples are integers 1 through 100.
% Examples:
%   sampleNumber = 1;   -> sample_0001
%   sampleNumber = 44;  -> sample_0044
%   sampleNumber = 100; -> sample_0100
sampleNumber = 13;

% Verify selected sample number
if ~isscalar(sampleNumber) || ...
        ~isnumeric(sampleNumber) || ...
        ~isfinite(sampleNumber) || ...
        sampleNumber ~= round(sampleNumber) || ...
        sampleNumber < 1 || ...
        sampleNumber > 100

    error('sampleNumber must be an integer from 1 through 100.');

end

% Create the four-digit HDC sample label once for universal filenames
sampleLabel = sprintf('%04d',sampleNumber);

% Select HDC2021 font dataset
% Valid options: 'Times' or 'Verdana'
fontName = 'Verdana';

% Verify selected font
if ~ismember(lower(fontName),{'times','verdana'})
    error('fontName must be either ''Times'' or ''Verdana''.');
end

% Select processing device
% Valid options: 'CPU' or 'GPU'
processingDevice = 'GPU';

% Verify selected processing device
if ~ismember(lower(processingDevice),{'cpu','gpu'})
    error('processingDevice must be either ''CPU'' or ''GPU''.');
end

% Configure GPU processing when requested
useGPU = strcmpi(processingDevice,'GPU');
gpuName = "CPU";

if useGPU
    if ~license('test','Distrib_Computing_Toolbox')
        error(['GPU processing requires MATLAB Parallel Computing Toolbox. ' ...
               'Set processingDevice = ''CPU'' or install/enable the toolbox.']);
    end

    try
        selectedGPU = gpuDevice;
        gpuName = string(selectedGPU.Name);
        fprintf('GPU processing enabled: %s\n',selectedGPU.Name);
    catch GPUError
        error(['GPU processing was requested, but MATLAB could not initialize ' ...
               'a compatible GPU. Details: %s'],GPUError.message);
    end
else
    fprintf('CPU processing enabled.\n');
end

% Base name used for all generated output files and folders
applicationName = 'MAT_494_Final_Project_Improvement_Attempt_Application';

% Display comparison figures after each reconstruction
showComparisonFigures = false;

% Save detailed MATLAB diagnostics for each step
saveStepDiagnostics = true;


%% Select required folders

fprintf('Select the folder containing the HDC2021 datasets.\n');

datasetFolder = uigetdir( ...
    pwd, ...
    'Select Folder Containing HDC2021 Datasets');

if datasetFolder == 0
    error('No HDC2021 dataset folder was selected.');
end


fprintf('\nSelect the folder where the outputs should be saved.\n');

outputBaseFolder = uigetdir( ...
    datasetFolder, ...
    'Select Folder for the Reconstruction Outputs');

if outputBaseFolder == 0
    error('No output folder was selected.');
end


%% Create main output folder

stepListLabel = sprintf('%d_',selectedSteps);
stepListLabel = stepListLabel(1:end-1);

finalOutputFolder = fullfile( ...
    outputBaseFolder, ...
    sprintf('%s_%s_%s_sample_%s_selected_steps_%s', ...
    applicationName,fontName,upper(processingDevice),sampleLabel,stepListLabel));

if ~exist(finalOutputFolder,'dir')
    mkdir(finalOutputFolder);
end


%% Gaussian PSF settings

% Gaussian PSF parameters used by the improved attempt
GaussianSupport_Improved = 261;
GaussianSigma_Improved = 45;

GaussianPSF_Improved = gaussian_psf( ...
    GaussianSupport_Improved, ...
    GaussianSigma_Improved);


%% Improved attempt reconstruction settings

options_Improved.maxIterations = 75;
options_Improved.initialStep = 0.10;
options_Improved.backtrackFactor = 0.5;
options_Improved.maxBacktracks = 20;
options_Improved.lambdaTV = 1e-3;
options_Improved.tvEpsilon = 1e-6;
options_Improved.lowerBound = 0;
options_Improved.upperBound = 1;

options_Improved.checkpointIterations = [ ...
    0 ...
    25 ...
    50 ...
    100 ...
    150 ...
    200 ...
    250 ...
    300 ...
    400 ...
    500 ...
    600];


%% Preallocate final results

selectedSteps = selectedSteps(:)';

if isempty(selectedSteps) || any(selectedSteps < 0) || any(selectedSteps > 19) || ...
        any(selectedSteps ~= round(selectedSteps)) || numel(unique(selectedSteps)) ~= numel(selectedSteps)
    error('selectedSteps must contain unique integers from 0 through 19.');
end

numberSteps = numel(selectedSteps);

Step_Improved = selectedSteps';

BestIteration_Improved = nan(numberSteps,1);
FinalIteration_Improved = nan(numberSteps,1);
InitialError_Improved = nan(numberSteps,1);
BestError_Improved = nan(numberSteps,1);
FinalError_Improved = nan(numberSteps,1);
Improvement_Improved = nan(numberSteps,1);
ForwardError_Improved = nan(numberSteps,1);
AdjointError_Improved = nan(numberSteps,1);
BlurredEdgeStrength_Improved = nan(numberSteps,1);
BestEdgeStrength_Improved = nan(numberSteps,1);
SharpEdgeStrength_Improved = nan(numberSteps,1);
EdgeStrengthChange_Improved = nan(numberSteps,1);
RuntimeSeconds_Improved = nan(numberSteps,1);

BlurredFile_Improved = strings(numberSteps,1);
SharpFile_Improved = strings(numberSteps,1);
OutputFile_Improved = strings(numberSteps,1);
FullOutputFile_Improved = strings(numberSteps,1);


%% Process selected HDC2021 steps

totalTimer_Improved = tic;

for resultIndex = 1:numberSteps

    step = selectedSteps(resultIndex);

    fprintf('\n');
    fprintf('========================================\n');
    fprintf('PROCESSING HDC2021 STEP %d\n',step);
    fprintf('SAMPLE %s\n',sampleLabel);
    fprintf('FONT %s\n',fontName);
    fprintf('PROCESSING DEVICE %s\n',upper(processingDevice));
    fprintf('========================================\n');


    %% Locate CAM02 blurred image and CAM01 sharp reference

    blurredPath = locate_hdc_image_Improved( ...
        datasetFolder, ...
        step, ...
        'CAM02', ...
        fontName, ...
        sampleNumber);

    sharpPath = locate_hdc_image_Improved( ...
        datasetFolder, ...
        step, ...
        'CAM01', ...
        fontName, ...
        sampleNumber);

    fprintf('CAM02: %s\n',blurredPath);
    fprintf('CAM01: %s\n',sharpPath);

    BlurredFile_Improved(resultIndex) = string(blurredPath);
    SharpFile_Improved(resultIndex) = string(sharpPath);


    %% Read images

    blurred_raw = imread(blurredPath);
    sharp_raw = imread(sharpPath);

    blurred = double(blurred_raw);
    sharp = double(sharp_raw);


    %% Convert RGB images to grayscale if necessary

    if ndims(blurred) == 3
        blurred = mean(blurred,3);
    end

    if ndims(sharp) == 3
        sharp = mean(sharp,3);
    end


    %% Verify image dimensions

    if ~isequal(size(blurred),size(sharp))
        error( ...
            ['CAM01 and CAM02 dimensions do not match for Step %d. ' ...
             'CAM02 = %d x %d, CAM01 = %d x %d.'], ...
            step, ...
            size(blurred,1),size(blurred,2), ...
            size(sharp,1),size(sharp,2));
    end

    [m,n] = size(blurred);

    fprintf('Image dimensions: %d x %d\n',m,n);


    %% Normalize CAM01 and CAM02

    scaleValue = max([ ...
        max(blurred(:)), ...
        max(sharp(:))]);

    if scaleValue <= 0
        error('Invalid image intensity scale for Step %d.',step);
    end

    blurred_n = blurred / scaleValue;
    sharp_n = sharp / scaleValue;


    %% Define expanded centered reconstruction ROI

    % Use a centered ROI with expanded width
    % to preserve the complete text lines for downstream OCR.
    roiHeight = min(900,m);
    roiWidth = min(2000,n);

    rowCenter = round(m/2);
    colCenter = round(n/2);

    rowStart = max( ...
        1, ...
        rowCenter - floor(roiHeight/2));

    rowEnd = min( ...
        m, ...
        rowStart + roiHeight - 1);

    rowStart = rowEnd - roiHeight + 1;

    colStart = max( ...
        1, ...
        colCenter - floor(roiWidth/2));

    colEnd = min( ...
        n, ...
        colStart + roiWidth - 1);

    colStart = colEnd - roiWidth + 1;

    blurredROI = blurred_n( ...
        rowStart:rowEnd, ...
        colStart:colEnd);

    sharpROI = sharp_n( ...
        rowStart:rowEnd, ...
        colStart:colEnd);

    fprintf( ...
        'ROI dimensions: %d x %d\n', ...
        size(blurredROI,1), ...
        size(blurredROI,2));


    %% Prepare processing arrays

    % Transfer the reconstruction data to the selected processing device.
    % GPU data remain on the GPU throughout validation and reconstruction.
    if useGPU
        blurredROI_processing = gpuArray(blurredROI);
        sharpROI_processing = gpuArray(sharpROI);
        GaussianPSF_processing = gpuArray(GaussianPSF_Improved);
    else
        blurredROI_processing = blurredROI;
        sharpROI_processing = sharpROI;
        GaussianPSF_processing = GaussianPSF_Improved;
    end


    %% Validate forward / adjoint operator

    validation_Improved = validate_operator( ...
        size(sharpROI_processing), ...
        GaussianPSF_processing, ...
        sprintf('Improved Attempt Gaussian - Step %d',step));

    adjointTolerance_Improved = 1e-10;

    if validation_Improved.relativeError >= adjointTolerance_Improved
        error( ...
            ['Improved Attempt operator failed the adjoint validation at Step %d. ' ...
             'Relative error = %.12e.'], ...
            step, ...
            validation_Improved.relativeError);
    end

    AdjointError_Improved(resultIndex) = ...
        validation_Improved.relativeError;


    %% Forward-model diagnostic

    predictionGaussian_Improved = apply_psf_reflexive( ...
        sharpROI_processing, ...
        GaussianPSF_processing);

    forwardErrorGaussian_Improved = norm( ...
        predictionGaussian_Improved(:) - blurredROI_processing(:)) / ...
        max(norm(blurredROI_processing(:)),eps);

    ForwardError_Improved(resultIndex) = ...
        forwardErrorGaussian_Improved;


    %% Run improved attempt reconstruction

    fprintf('\nStarting Improved Attempt reconstruction for Step %d...\n',step);

    reconstructionTimer_Improved = tic;

    [resultGaussian_Improved,historyGaussian_Improved] = ...
        reconstruct_improved_attempt( ...
        blurredROI_processing, ...
        sharpROI_processing, ...
        GaussianPSF_processing, ...
        options_Improved);

    runtimeGaussian_Improved = toc(reconstructionTimer_Improved);

    % Return reconstruction outputs and histories to CPU memory before
    % saving files, creating figures, or storing MATLAB diagnostics.
    if useGPU
        resultGaussian_Improved = gather(resultGaussian_Improved);
        historyGaussian_Improved = gather_history(historyGaussian_Improved);
        predictionGaussian_Improved = gather(predictionGaussian_Improved);
        forwardErrorGaussian_Improved = gather(forwardErrorGaussian_Improved);
        validation_Improved = gather_validation(validation_Improved);
    end


    %% Extract best improved reconstruction

    bestImage_Improved = ...
        historyGaussian_Improved.bestImage;

    bestError_Improved = ...
        historyGaussian_Improved.bestError;

    bestIteration_Improved = ...
        historyGaussian_Improved.bestIteration;

    finalIteration_Improved = ...
        historyGaussian_Improved.finalIteration;

    initialError_Improved = ...
        historyGaussian_Improved.relativeError(1);

    finalError_Improved = ...
        historyGaussian_Improved.relativeError(end);


    %% Calculate reconstruction improvement

    improvement_Improved = 100 * ...
        (initialError_Improved - bestError_Improved) / ...
        max(initialError_Improved,eps);


    %% Calculate edge-strength diagnostics

    blurredEdgeStrength_Improved = ...
        calculate_edge_strength(blurredROI);

    bestEdgeStrength_Improved = ...
        calculate_edge_strength(bestImage_Improved);

    sharpEdgeStrength_Improved = ...
        calculate_edge_strength(sharpROI);

    % Report the percent change in edge strength relative to CAM02.
    % Positive values mean stronger reconstructed edges; negative values
    % mean the reconstruction has weaker edges than the blurred input.
    edgeStrengthChange_Improved = 100 * ...
        (bestEdgeStrength_Improved - blurredEdgeStrength_Improved) / ...
        max(abs(blurredEdgeStrength_Improved),eps);


    %% Store numerical results

    BestIteration_Improved(resultIndex) = ...
        bestIteration_Improved;

    FinalIteration_Improved(resultIndex) = ...
        finalIteration_Improved;

    InitialError_Improved(resultIndex) = ...
        initialError_Improved;

    BestError_Improved(resultIndex) = ...
        bestError_Improved;

    FinalError_Improved(resultIndex) = ...
        finalError_Improved;

    Improvement_Improved(resultIndex) = ...
        improvement_Improved;

    BlurredEdgeStrength_Improved(resultIndex) = ...
        blurredEdgeStrength_Improved;

    BestEdgeStrength_Improved(resultIndex) = ...
        bestEdgeStrength_Improved;

    SharpEdgeStrength_Improved(resultIndex) = ...
        sharpEdgeStrength_Improved;

    EdgeStrengthChange_Improved(resultIndex) = ...
        edgeStrengthChange_Improved;

    RuntimeSeconds_Improved(resultIndex) = ...
        runtimeGaussian_Improved;


    %% Create step-specific output folder

    stepOutputFolder = fullfile( ...
        finalOutputFolder, ...
        sprintf('%s_%s_%s_step_%02d_OUTPUT', ...
        applicationName,fontName,upper(processingDevice),step));

    if ~exist(stepOutputFolder,'dir')
        mkdir(stepOutputFolder);
    end


    %% Save best improved reconstruction

    reconstructedName_Improved = sprintf( ...
        '%s_%s_step_%02d_sample_%s_best_ROI.png', ...
        applicationName, ...
        fontName, ...
        step, ...
        sampleLabel);

    reconstructedPath_Improved = fullfile( ...
        stepOutputFolder, ...
        reconstructedName_Improved);

    bestImage_uint16_Improved = uint16( ...
        round( ...
        min(max(bestImage_Improved,0),1) * 65535));

    imwrite( ...
        bestImage_uint16_Improved, ...
        reconstructedPath_Improved);

    OutputFile_Improved(resultIndex) = ...
        string(reconstructedPath_Improved);


    %% Create and save original-dimension OCR-friendly composite

    % Start from the complete CAM02 image and replace only the validated
    % reconstruction ROI with the best improved reconstruction. This preserves
    % the original HDC image dimensions and all text outside the ROI.
    fullComposite_Improved = blurred;

    reconstructedROI_originalScale_Improved = ...
        min(max(bestImage_Improved,0),1) * scaleValue;

    fullComposite_Improved( ...
        rowStart:rowEnd, ...
        colStart:colEnd) = ...
        reconstructedROI_originalScale_Improved;

    fullCompositeName_Improved = sprintf( ...
        '%s_%s_step_%02d_sample_%s_FULL.png', ...
        applicationName, ...
        fontName, ...
        step, ...
        sampleLabel);

    fullCompositePath_Improved = fullfile( ...
        stepOutputFolder, ...
        fullCompositeName_Improved);

    if isinteger(blurred_raw)
        fullCompositeToWrite_Improved = cast( ...
            round(min(max(fullComposite_Improved,0), ...
            double(intmax(class(blurred_raw))))), ...
            class(blurred_raw));
    else
        fullCompositeToWrite_Improved = fullComposite_Improved;
    end

    imwrite( ...
        fullCompositeToWrite_Improved, ...
        fullCompositePath_Improved);

    FullOutputFile_Improved(resultIndex) = ...
        string(fullCompositePath_Improved);


    %% Save separate 8-bit OCR-compatible full reconstruction

    % Convert the complete full-size composite to 8-bit grayscale using
    % the same intensity scale already used to normalize the HDC images.
    % This avoids changing the reconstruction itself while producing an
    % image format compatible with the TU Berlin OCR evaluation code.
    fullCompositeNormalized_Improved = ...
        fullComposite_Improved / scaleValue;

    fullCompositeNormalized_Improved = ...
        min(max(fullCompositeNormalized_Improved,0),1);

    fullCompositeOCR_uint8_Improved = uint8( ...
        round(fullCompositeNormalized_Improved * 255));

    fullCompositeOCRName_Improved = sprintf( ...
        '%s_%s_step_%02d_sample_%s_FULL_OCR_8BIT.png', ...
        applicationName, ...
        fontName, ...
        step, ...
        sampleLabel);

    fullCompositeOCRPath_Improved = fullfile( ...
        stepOutputFolder, ...
        fullCompositeOCRName_Improved);

    imwrite( ...
        fullCompositeOCR_uint8_Improved, ...
        fullCompositeOCRPath_Improved);

    fprintf('Saved 8-bit OCR image:       %s\n', ...
        fullCompositeOCRPath_Improved);


    %% Save CAM02 and CAM01 ROIs for exact common-region comparisons

    blurredROIPath_Improved = fullfile( ...
        stepOutputFolder, ...
        sprintf( ...
        '%s_%s_CAM02_step_%02d_sample_%s_ROI.png', ...
        applicationName,fontName,step,sampleLabel));

    sharpROIPath_Improved = fullfile( ...
        stepOutputFolder, ...
        sprintf( ...
        '%s_%s_CAM01_step_%02d_sample_%s_ROI.png', ...
        applicationName,fontName,step,sampleLabel));

    imwrite( ...
        uint16(round(min(max(blurredROI,0),1)*65535)), ...
        blurredROIPath_Improved);

    imwrite( ...
        uint16(round(min(max(sharpROI,0),1)*65535)), ...
        sharpROIPath_Improved);


    %% Save detailed diagnostics for current step

    if saveStepDiagnostics

        diagnosticsPath_Improved = fullfile( ...
            stepOutputFolder, ...
            sprintf( ...
            '%s_%s_step_%02d_sample_%s_diagnostics.mat', ...
            applicationName,fontName,step,sampleLabel));

        save( ...
            diagnosticsPath_Improved, ...
            'historyGaussian_Improved', ...
            'resultGaussian_Improved', ...
            'bestImage_Improved', ...
            'bestError_Improved', ...
            'bestIteration_Improved', ...
            'finalError_Improved', ...
            'finalIteration_Improved', ...
            'initialError_Improved', ...
            'improvement_Improved', ...
            'forwardErrorGaussian_Improved', ...
            'validation_Improved', ...
            'runtimeGaussian_Improved', ...
            'blurredEdgeStrength_Improved', ...
            'bestEdgeStrength_Improved', ...
            'sharpEdgeStrength_Improved', ...
            'edgeStrengthChange_Improved', ...
            'GaussianPSF_Improved', ...
            'options_Improved', ...
            'rowStart', ...
            'rowEnd', ...
            'colStart', ...
            'colEnd', ...
            'blurredPath', ...
            'sharpPath', ...
            'fullCompositePath_Improved', ...
            'processingDevice', ...
            'gpuName');

    end


    %% Display comparison figure

    if showComparisonFigures

        figure;

        tiledlayout( ...
            1,3, ...
            'TileSpacing','compact', ...
            'Padding','compact');

        nexttile;
        imagesc(blurredROI);
        axis image off;
        colormap gray;
        title({ ...
            'CAM02 Blurred ROI', ...
            sprintf('Error = %.5f',initialError_Improved)});

        nexttile;
        imagesc(bestImage_Improved);
        axis image off;
        colormap gray;
        title({ ...
            'Improved Attempt Best Reconstruction', ...
            sprintf('Best k = %d',bestIteration_Improved), ...
            sprintf('Error = %.5f',bestError_Improved)});

        nexttile;
        imagesc(sharpROI);
        axis image off;
        colormap gray;
        title('CAM01 Sharp ROI');

        sgtitle(sprintf( ...
            'HDC2021 Step %d - Sample %04d - ImprovedAttempt', ...
            step,sampleNumber));

    end


    %% Print current step results

    fprintf('\n');
    fprintf('STEP %d IMPROVED ATTEMPT RESULTS\n',step);
    fprintf('----------------------------------------\n');
    fprintf('Best iteration:             %d\n',bestIteration_Improved);
    fprintf('Final iteration:            %d\n',finalIteration_Improved);
    fprintf('Initial blurred error:      %.8f\n',initialError_Improved);
    fprintf('Best improved attempt error:             %.8f\n',bestError_Improved);
    fprintf('Final improved attempt error:            %.8f\n',finalError_Improved);
    fprintf('Improvement from blurred:   %.4f %%\n',improvement_Improved);
    fprintf('Forward-model error:        %.8f\n',forwardErrorGaussian_Improved);
    fprintf('Adjoint error:              %.12e\n',validation_Improved.relativeError);
    fprintf('Edge strength change:       %.4f %%\n',edgeStrengthChange_Improved);
    fprintf('Runtime:                    %.2f seconds\n',runtimeGaussian_Improved);
    fprintf('Saved ROI reconstruction:   %s\n',reconstructedPath_Improved);
    fprintf('Saved full-size composite:  %s\n',fullCompositePath_Improved);

end


%% Total runtime

totalRuntime_Improved = toc(totalTimer_Improved);


%% Create final ImprovedAttempt results table

results_Improved = table( ...
    Step_Improved, ...
    BestIteration_Improved, ...
    FinalIteration_Improved, ...
    InitialError_Improved, ...
    BestError_Improved, ...
    FinalError_Improved, ...
    Improvement_Improved, ...
    ForwardError_Improved, ...
    AdjointError_Improved, ...
    BlurredEdgeStrength_Improved, ...
    BestEdgeStrength_Improved, ...
    SharpEdgeStrength_Improved, ...
    EdgeStrengthChange_Improved, ...
    RuntimeSeconds_Improved, ...
    BlurredFile_Improved, ...
    SharpFile_Improved, ...
    OutputFile_Improved, ...
    FullOutputFile_Improved);


%% Display final results

fprintf('\n');
fprintf('========================================\n');
fprintf('FINAL IMPROVED ATTEMPT RESULTS - ALL STEPS\n');
fprintf('========================================\n\n');

disp(results_Improved);

fprintf('\nTotal improved attempt batch runtime: %.2f seconds\n', ...
    totalRuntime_Improved);

fprintf('Total improved attempt batch runtime: %.2f minutes\n', ...
    totalRuntime_Improved/60);

fprintf('Total improved attempt batch runtime: %.2f hours\n', ...
    totalRuntime_Improved/3600);


%% Save final results table

resultsMATPath_Improved = fullfile( ...
    finalOutputFolder, ...
    sprintf( ...
    '%s_%s_sample_%s_selected_steps_%s_results.mat', ...
    applicationName,fontName,sampleLabel,stepListLabel));

save( ...
    resultsMATPath_Improved, ...
    'results_Improved', ...
    'totalRuntime_Improved', ...
    'GaussianPSF_Improved', ...
    'options_Improved', ...
    'sampleNumber', ...
    'sampleLabel', ...
    'selectedSteps', ...
    'fontName', ...
    'applicationName');


resultsCSVPath_Improved = fullfile( ...
    finalOutputFolder, ...
    sprintf( ...
    '%s_%s_sample_%s_selected_steps_%s_results.csv', ...
    applicationName,fontName,sampleLabel,stepListLabel));

writetable( ...
    results_Improved, ...
    resultsCSVPath_Improved);


fprintf('\nFinal MAT results saved to:\n%s\n', ...
    resultsMATPath_Improved);

fprintf('\nFinal CSV results saved to:\n%s\n', ...
    resultsCSVPath_Improved);

fprintf('\n========================================\n');
fprintf('IMPROVED ATTEMPT BATCH APPLICATION COMPLETE\n');
fprintf('========================================\n');


%% ================================================================
% Local function: Locate HDC image
% ================================================================

function imagePath = locate_hdc_image_Improved( ...
    datasetFolder, ...
    step, ...
    cameraName, ...
    fontName, ...
    sampleNumber)


%% Recursively locate TIFF files for requested sample

sampleToken = sprintf('*sample_%04d*.tif',sampleNumber);

candidateFiles = dir( ...
    fullfile( ...
    datasetFolder, ...
    '**', ...
    sampleToken));


%% Find image matching requested step, font, and camera

matchingPaths = strings(0,1);

for i = 1:length(candidateFiles)

    candidatePath = fullfile( ...
        candidateFiles(i).folder, ...
        candidateFiles(i).name);

    candidatePathLower = lower(candidatePath);
    candidateNameLower = lower(candidateFiles(i).name);

    % Ignore macOS ZIP metadata and AppleDouble resource-fork files
    isMacMetadata = contains( ...
        candidatePathLower, ...
        lower([filesep '__MACOSX' filesep])) || ...
        startsWith(candidateFiles(i).name,'._') || ...
        strcmpi(candidateFiles(i).name,'.DS_Store');

    if isMacMetadata
        continue;
    end

    stepToken = sprintf('focusstep_%d_',step);
    cameraToken = lower([filesep cameraName filesep]);
    fontToken = lower([filesep fontName filesep]);

    stepMatches = contains( ...
        candidateNameLower, ...
        stepToken);

    cameraMatches = contains( ...
        candidatePathLower, ...
        cameraToken);

    fontMatches = contains( ...
        candidatePathLower, ...
        fontToken);

    if stepMatches && cameraMatches && fontMatches
        matchingPaths(end+1,1) = string(candidatePath); %#ok<AGROW>
    end

end


%% Verify exactly one matching image was found

if isempty(matchingPaths)

    error( ...
        ['Could not locate Step %d, %s, %s, sample %04d beneath:\n%s\n' ...
         'Verify that the selected folder contains the original HDC2021 datasets.'], ...
        step, ...
        fontName, ...
        cameraName, ...
        sampleNumber, ...
        datasetFolder);

end


if length(matchingPaths) > 1

    fprintf('\nMultiple valid candidate images were found:\n');

    for i = 1:length(matchingPaths)
        fprintf('  %s\n',matchingPaths(i));
    end

    error( ...
        ['More than one Step %d, %s, %s, sample %04d image was found. ' ...
         'Check the selected dataset folder for duplicate HDC2021 copies.'], ...
        step, ...
        fontName, ...
        cameraName, ...
        sampleNumber);

end


imagePath = char(matchingPaths(1));

end



%% ================================================================
% Local function: Edge strength
% ================================================================

function edgeStrength = ...
    calculate_edge_strength(x)


dx = zeros(size(x),'like',x);
dy = zeros(size(x),'like',x);


dx(:,1:end-1) = ...
    x(:,2:end) - ...
    x(:,1:end-1);


dy(1:end-1,:) = ...
    x(2:end,:) - ...
    x(1:end-1,:);


gradientMagnitudeSquared = ...
    dx.^2 + dy.^2;


edgeStrength = sqrt( ...
    mean( ...
    gradientMagnitudeSquared(:)));

end

%% ================================================================
% Embedded local function
% ================================================================

function [result,history] = reconstruct_improved_attempt( ...
    blurred, ...
    sharp, ...
    psf, ...
    options)

%% Improved attempt reconstruction
%
% Reconstruction using the selected Gaussian PSF.
%
% This version:
%
%   - uses a validated reflexive convolution reconstruction method
%   - runs for a longer iteration range
%   - stores selected reconstruction checkpoints
%   - tracks reconstruction error
%   - tracks objective components
%   - tracks gradient norm
%   - tracks accepted step size
%   - tracks image edge strength
%
% The method tracks reconstruction quality throughout the requested
% iteration range and retains the best reconstruction.


%% Read options

maxIterations = ...
    options.maxIterations;

initialStep = ...
    options.initialStep;

backtrackFactor = ...
    options.backtrackFactor;

maxBacktracks = ...
    options.maxBacktracks;

lambdaTV = ...
    options.lambdaTV;

tvEpsilon = ...
    options.tvEpsilon;

lowerBound = ...
    options.lowerBound;

upperBound = ...
    options.upperBound;

checkpointIterations = ...
    options.checkpointIterations;


%% Initialize reconstruction
%
% Start directly from the blurred image.

x = blurred;


%% Allocate history

history.relativeError = ...
    zeros(maxIterations+1,1,'like',x);

history.dataFidelity = ...
    zeros(maxIterations+1,1,'like',x);

history.tvValue = ...
    zeros(maxIterations+1,1,'like',x);

history.objective = ...
    zeros(maxIterations+1,1,'like',x);

history.gradientNorm = ...
    zeros(maxIterations+1,1,'like',x);

history.stepSize = ...
    zeros(maxIterations,1,'like',x);

history.edgeStrength = ...
    zeros(maxIterations+1,1,'like',x);


%% Allocate checkpoints

numberCheckpoints = ...
    length(checkpointIterations);

history.checkpointIterations = ...
    checkpointIterations;

history.checkpointImages = ...
    cell(numberCheckpoints,1);

history.checkpointErrors = ...
    nan(numberCheckpoints,1,'like',x);

history.checkpointEdgeStrength = ...
    nan(numberCheckpoints,1,'like',x);


%% Initial objective

[dataValue, ...
 tvValue, ...
 objectiveValue] = ...
    objective_function( ...
        x, ...
        blurred, ...
        psf, ...
        lambdaTV, ...
        tvEpsilon);


%% Initial reconstruction error

relativeError = ...
    norm( ...
    x(:) - sharp(:)) / ...
    max(norm(sharp(:)),eps);


%% Initial edge strength

edgeStrength = ...
    edge_strength(x);


%% Store initial history

history.relativeError(1) = ...
    relativeError;

history.dataFidelity(1) = ...
    dataValue;

history.tvValue(1) = ...
    tvValue;

history.objective(1) = ...
    objectiveValue;

history.edgeStrength(1) = ...
    edgeStrength;


%% Initialize best reconstruction

bestError = ...
    relativeError;

bestIteration = 0;

bestImage = x;


%% Store iteration-zero checkpoint

checkpointIndex = ...
    find( ...
    checkpointIterations == 0, ...
    1);

if ~isempty(checkpointIndex)

    history.checkpointImages{checkpointIndex} = ...
        x;

    history.checkpointErrors(checkpointIndex) = ...
        relativeError;

    history.checkpointEdgeStrength(checkpointIndex) = ...
        edgeStrength;

end


%% Print initial state

fprintf('\n');

fprintf([ ...
    'Iter %3d | ' ...
    'error = %.8f | ' ...
    'data = %.6e | ' ...
    'TV = %.6e | ' ...
    'J = %.6e | ' ...
    'edge = %.6e\n'], ...
    0, ...
    to_cpu_scalar(relativeError), ...
    to_cpu_scalar(dataValue), ...
    to_cpu_scalar(tvValue), ...
    to_cpu_scalar(objectiveValue), ...
    to_cpu_scalar(edgeStrength));


%% Main loop

finalIteration = 0;


for k = 1:maxIterations

    %% Forward model

    Ax = ...
        apply_psf_reflexive( ...
            x, ...
            psf);


    %% Residual

    residual = ...
        Ax - blurred;


    %% Data gradient
    %
    % The symmetric reflexive operator is used for both the forward
    % and adjoint operations after validation.

    gradientData = ...
        apply_psf_reflexive( ...
            residual, ...
            psf);


    %% TV gradient

    [gradientTV,currentTV] = ...
        tv_gradient( ...
            x, ...
            tvEpsilon);


    %% Full gradient

    gradient = ...
        gradientData + ...
        lambdaTV * gradientTV;


    %% Gradient norm

    gradientNorm = ...
        norm(gradient(:));


    %% Current objective

    currentData = ...
        0.5 * ...
        sum(residual(:).^2);

    currentObjective = ...
        currentData + ...
        lambdaTV * currentTV;


    %% Backtracking line search

    step = ...
        initialStep;

    accepted = false;


    for bt = 1:maxBacktracks

        %% Candidate reconstruction

        xCandidate = ...
            x - ...
            step * gradient;


        %% Projection to valid intensity range

        xCandidate = ...
            min( ...
                max( ...
                    xCandidate, ...
                    lowerBound), ...
                upperBound);


        %% Candidate objective

        [candidateData, ...
         candidateTV, ...
         candidateObjective] = ...
            objective_function( ...
                xCandidate, ...
                blurred, ...
                psf, ...
                lambdaTV, ...
                tvEpsilon);


        %% Accept only objective decrease

        if to_cpu_scalar(candidateObjective < ...
                currentObjective)

            accepted = true;

            break;

        end


        %% Backtrack

        step = ...
            step * ...
            backtrackFactor;

    end


    %% Stop if no valid step exists

    if ~accepted

        fprintf('\n');

        fprintf( ...
            ['WARNING: No decreasing step found ' ...
             'at iteration %d.\n'], ...
            k);

        break;

    end


    %% Accept reconstruction update

    x = ...
        xCandidate;

    finalIteration = ...
        k;


    %% Reconstruction error

    relativeError = ...
        norm( ...
        x(:) - sharp(:)) / ...
        max(norm(sharp(:)),eps);


    %% Edge strength

    edgeStrength = ...
        edge_strength(x);


    %% Store history

    history.relativeError(k+1) = ...
        relativeError;

    history.dataFidelity(k+1) = ...
        candidateData;

    history.tvValue(k+1) = ...
        candidateTV;

    history.objective(k+1) = ...
        candidateObjective;

    history.gradientNorm(k+1) = ...
        gradientNorm;

    history.stepSize(k) = ...
        step;

    history.edgeStrength(k+1) = ...
        edgeStrength;


    %% Update best reconstruction

    if to_cpu_scalar(relativeError < ...
            bestError)

        bestError = ...
            relativeError;

        bestIteration = ...
            k;

        bestImage = ...
            x;

    end


    %% Save requested checkpoint

    checkpointIndex = ...
        find( ...
        checkpointIterations == k, ...
        1);

    if ~isempty(checkpointIndex)

        history.checkpointImages{checkpointIndex} = ...
            x;

        history.checkpointErrors(checkpointIndex) = ...
            relativeError;

        history.checkpointEdgeStrength(checkpointIndex) = ...
            edgeStrength;

    end


    %% Print every 25 iterations

    if mod(k,25) == 0 || ...
            k == 1

        fprintf([ ...
            'Iter %3d | ' ...
            'error = %.8f | ' ...
            'J = %.6e | ' ...
            '|g| = %.4e | ' ...
            'step = %.4e | ' ...
            'edge = %.6e\n'], ...
            k, ...
            to_cpu_scalar(relativeError), ...
            to_cpu_scalar(candidateObjective), ...
            to_cpu_scalar(gradientNorm), ...
            step, ...
            to_cpu_scalar(edgeStrength));

    end

end


%% Trim history

lastIndex = ...
    finalIteration + 1;


history.relativeError = ...
    history.relativeError(1:lastIndex);

history.dataFidelity = ...
    history.dataFidelity(1:lastIndex);

history.tvValue = ...
    history.tvValue(1:lastIndex);

history.objective = ...
    history.objective(1:lastIndex);

history.gradientNorm = ...
    history.gradientNorm(1:lastIndex);

history.edgeStrength = ...
    history.edgeStrength(1:lastIndex);


if finalIteration > 0

    history.stepSize = ...
        history.stepSize(1:finalIteration);

else

    history.stepSize = [];

end


%% Save best reconstruction information

history.bestError = ...
    bestError;

history.bestIteration = ...
    bestIteration;

history.bestImage = ...
    bestImage;

history.finalIteration = ...
    finalIteration;


%% Final reconstruction

result = ...
    x;

end


%% ================================================================
% Objective
% ================================================================

function [dataValue, ...
          tvValue, ...
          objectiveValue] = ...
    objective_function( ...
        x, ...
        blurred, ...
        psf, ...
        lambdaTV, ...
        tvEpsilon)


%% Forward model

Ax = ...
    apply_psf_reflexive( ...
        x, ...
        psf);


%% Residual

residual = ...
    Ax - blurred;


%% Data fidelity

dataValue = ...
    0.5 * ...
    sum(residual(:).^2);


%% TV value

[~,tvValue] = ...
    tv_gradient( ...
        x, ...
        tvEpsilon);


%% Total objective

objectiveValue = ...
    dataValue + ...
    lambdaTV * tvValue;

end


%% ================================================================
% Smoothed isotropic TV gradient
% ================================================================

function [gradientTV,tvValue] = ...
    tv_gradient( ...
        x, ...
        epsilonTV)


%% Forward differences

dx = ...
    zeros(size(x),'like',x);

dy = ...
    zeros(size(x),'like',x);


dx(:,1:end-1) = ...
    x(:,2:end) - ...
    x(:,1:end-1);


dy(1:end-1,:) = ...
    x(2:end,:) - ...
    x(1:end-1,:);


%% Smoothed gradient magnitude

magnitude = ...
    sqrt( ...
        dx.^2 + ...
        dy.^2 + ...
        epsilonTV^2);


%% TV value

tvValue = ...
    sum(magnitude(:));


%% Normalized gradient components

px = ...
    dx ./ magnitude;

py = ...
    dy ./ magnitude;


%% Negative divergence

gradientTV = ...
    zeros(size(x),'like',x);


%% Horizontal contribution

gradientTV(:,1) = ...
    gradientTV(:,1) - ...
    px(:,1);


if size(x,2) > 2

    gradientTV(:,2:end-1) = ...
        gradientTV(:,2:end-1) + ...
        px(:,1:end-2) - ...
        px(:,2:end-1);

end


gradientTV(:,end) = ...
    gradientTV(:,end) + ...
    px(:,end-1);


%% Vertical contribution

gradientTV(1,:) = ...
    gradientTV(1,:) - ...
    py(1,:);


if size(x,1) > 2

    gradientTV(2:end-1,:) = ...
        gradientTV(2:end-1,:) + ...
        py(1:end-2,:) - ...
        py(2:end-1,:);

end


gradientTV(end,:) = ...
    gradientTV(end,:) + ...
    py(end-1,:);

end


%% ================================================================
% Edge strength
% ================================================================

function edgeStrength = ...
    edge_strength(x)


%% Forward differences

dx = ...
    zeros(size(x),'like',x);

dy = ...
    zeros(size(x),'like',x);


dx(:,1:end-1) = ...
    x(:,2:end) - ...
    x(:,1:end-1);


dy(1:end-1,:) = ...
    x(2:end,:) - ...
    x(1:end-1,:);


%% RMS gradient magnitude
%
% Larger values generally indicate stronger image transitions.

gradientMagnitudeSquared = ...
    dx.^2 + ...
    dy.^2;


edgeStrength = ...
    sqrt( ...
        mean( ...
            gradientMagnitudeSquared(:)));

end


%% ================================================================
% Embedded local function
% ================================================================

function psf = gaussian_psf( ...
    supportSize, ...
    sigma)

%% Gaussian PSF generator
%
% Creates a normalized centered isotropic Gaussian PSF.

if mod(supportSize,2) == 0
    error('PSF support size must be odd.');
end

if sigma <= 0
    error('Sigma must be positive.');
end


halfSize = ...
    floor(supportSize/2);


[x,y] = meshgrid( ...
    -halfSize:halfSize, ...
    -halfSize:halfSize);


psf = exp( ...
    -(x.^2 + y.^2) / ...
    (2*sigma^2));


psfSum = sum(psf(:));

if psfSum <= 0
    error('Invalid Gaussian PSF.');
end


psf = psf / psfSum;

end


%% ================================================================
% Embedded local function
% ================================================================

function output = apply_psf_reflexive( ...
    inputImage, ...
    psf)

%% Apply PSF using reflexive boundary conditions

inputImage = double(inputImage);
psf = double(psf);


%% Determine padding

padRows = ...
    floor(size(psf,1)/2);

padCols = ...
    floor(size(psf,2)/2);


%% Reflexive padding

paddedImage = ...
    padarray( ...
    inputImage, ...
    [padRows padCols], ...
    'symmetric', ...
    'both');


%% Convolution

filteredPadded = ...
    conv2( ...
    paddedImage, ...
    psf, ...
    'same');


%% Crop back to original image size

rowStart = padRows + 1;

rowEnd = ...
    rowStart + ...
    size(inputImage,1) - 1;

colStart = padCols + 1;

colEnd = ...
    colStart + ...
    size(inputImage,2) - 1;


output = ...
    filteredPadded( ...
    rowStart:rowEnd, ...
    colStart:colEnd);

end


%% ================================================================
% Local function: Return scalar value in CPU memory
% ================================================================

function value = to_cpu_scalar(value)

if isa(value,'gpuArray')
    value = gather(value);
end

end


%% ================================================================
% Local function: Gather reconstruction history from GPU
% ================================================================

function history = gather_history(history)

fields = fieldnames(history);

for i = 1:numel(fields)
    fieldName = fields{i};
    fieldValue = history.(fieldName);

    if isa(fieldValue,'gpuArray')
        history.(fieldName) = gather(fieldValue);
    elseif iscell(fieldValue)
        for j = 1:numel(fieldValue)
            if isa(fieldValue{j},'gpuArray')
                fieldValue{j} = gather(fieldValue{j});
            end
        end
        history.(fieldName) = fieldValue;
    end
end

end


%% ================================================================
% Local function: Gather validation structure from GPU
% ================================================================

function validation = gather_validation(validation)

fields = fieldnames(validation);

for i = 1:numel(fields)
    fieldName = fields{i};
    if isa(validation.(fieldName),'gpuArray')
        validation.(fieldName) = gather(validation.(fieldName));
    end
end

end


%% ================================================================
% Embedded local function
% ================================================================

function validation = validate_operator( ...
    imageSize, ...
    psf, ...
    modelName)

%% Forward / adjoint operator validation
%
% Tests:
%
%       <A x, y> = <x, A^T y>
%
% For the current reconstruction implementation, we are
% testing the hypothesis that the symmetric reflexive
% convolution operator can be used for both A and A^T.
%
% If this validation fails, reconstruction must stop.

fprintf('\n');
fprintf('----------------------------------------\n');
fprintf('Adjoint test: %s\n',modelName);
fprintf('----------------------------------------\n');


%% Random test vectors

x = randn(imageSize,'like',psf);

y = randn(imageSize,'like',psf);


%% Forward operation

Ax = ...
    apply_psf_reflexive( ...
        x, ...
        psf);


%% Candidate adjoint operation
%
% This is the assumption we are validating.

ATy = ...
    apply_psf_reflexive( ...
        y, ...
        psf);


%% Inner products

leftInnerProduct = ...
    sum(Ax(:) .* y(:));

rightInnerProduct = ...
    sum(x(:) .* ATy(:));


%% Relative adjoint error

denominator = max([ ...
    abs(leftInnerProduct), ...
    abs(rightInnerProduct), ...
    eps]);


relativeError = ...
    abs( ...
    leftInnerProduct - ...
    rightInnerProduct) / ...
    denominator;

% Validation scalars are returned in CPU memory so they can be used by
% ordinary MATLAB control flow and saved without GPU-specific handling.
leftInnerProduct = to_cpu_scalar(leftInnerProduct);
rightInnerProduct = to_cpu_scalar(rightInnerProduct);
relativeError = to_cpu_scalar(relativeError);


%% Print result

fprintf( ...
    '<Ax,y>   = %.12e\n', ...
    leftInnerProduct);

fprintf( ...
    '<x,A''y> = %.12e\n', ...
    rightInnerProduct);

fprintf( ...
    'Relative adjoint error = %.12e\n', ...
    relativeError);


%% Output structure

validation.modelName = ...
    modelName;

validation.leftInnerProduct = ...
    leftInnerProduct;

validation.rightInnerProduct = ...
    rightInnerProduct;

validation.relativeError = ...
    relativeError;

end

