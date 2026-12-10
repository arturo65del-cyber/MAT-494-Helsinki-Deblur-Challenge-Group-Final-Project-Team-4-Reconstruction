%% Arturo Delgado's MAT 494 Final Project
% Team 4 Original UNIMORE Algorithm - Universal HDC2021 Application
%
% Single-file implementation of the original UNIMORE L2-TV / SGP method.
% The reconstruction mathematics follow the original Team 4 code:
%   - category-dependent disk PSF
%   - zero-boundary convolution using conv2(...,'same')
%   - rho estimated from the observed image
%   - constrained L2-TV reconstruction
%   - Scaled Gradient Projection (SGP)
%   - Armijo backtracking
%   - adaptive Barzilai-Borwein step lengths
%
% Added functionality is diagnostic/evaluation only. It does NOT change
% the reconstruction objective or iterative update equations.
%
% Quantitative comparison metrics are calculated on the COMPLETE image,
% not on a cropped ROI, so they correspond to the full reconstruction
% used for OCR comparison.

clear;
clc;
close all;

fprintf('========================================\n');
fprintf('TEAM 4 ORIGINAL UNIMORE ALGORITHM APPLICATION\n');
fprintf('HDC2021 SELECTED STEPS\n');
fprintf('========================================\n\n');


%% User-defined test settings

% Select HDC blur categories to test.
% Examples:
%   selectedSteps = 0:19;
%   selectedSteps = [0 2 4 6 8 10 12];
%   selectedSteps = 6;
selectedSteps = [0 2 4 6 8 10 12];

% Define sample number used for all blur categories.
% Valid HDC2021 samples are integers 1 through 100.
sampleNumber = 13;

% Select HDC2021 font dataset.
% Valid options: 'Times' or 'Verdana'.
fontName = 'Verdana';

% Display comparison figures after each reconstruction.
showComparisonFigures = false;

% Save detailed MATLAB diagnostics for each step.
saveStepDiagnostics = true;

% Original UNIMORE solver verbosity.
verboseOriginal = 1;


%% Verify user settings

selectedSteps = selectedSteps(:)';

if isempty(selectedSteps) || ...
        any(selectedSteps < 0) || ...
        any(selectedSteps > 19) || ...
        any(selectedSteps ~= round(selectedSteps)) || ...
        numel(unique(selectedSteps)) ~= numel(selectedSteps)

    error('selectedSteps must contain unique integers from 0 through 19.');
end

if ~isscalar(sampleNumber) || ...
        ~isnumeric(sampleNumber) || ...
        ~isfinite(sampleNumber) || ...
        sampleNumber ~= round(sampleNumber) || ...
        sampleNumber < 1 || ...
        sampleNumber > 100

    error('sampleNumber must be an integer from 1 through 100.');
end

if ~ismember(lower(fontName),{'times','verdana'})
    error('fontName must be either ''Times'' or ''Verdana''.');
end

sampleLabel = sprintf('%04d',sampleNumber);
applicationName = 'MAT_494_Final_Project_Team_4_Original_Algorithm_Application';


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
    sprintf('%s_%s_sample_%s_selected_steps_%s', ...
    applicationName,fontName,sampleLabel,stepListLabel));

if ~exist(finalOutputFolder,'dir')
    mkdir(finalOutputFolder);
end


%% Original UNIMORE fixed solver settings

sigma_Original = 13;
delta_Original = 0.1;
lowerBound_Original = 0;
upperBound_Original = 255;
maxIterations_Original = 200;
tolerance_Original = 1e-8;
lineSearchMemory_Original = 1;


%% Preallocate final results

numberSteps = numel(selectedSteps);

Step_Original = selectedSteps';
Iterations_Original = nan(numberSteps,1);
Rho_Original = nan(numberSteps,1);
NPSF_Original = nan(numberSteps,1);
PSFRadius_Original = nan(numberSteps,1);
InitialError_Original = nan(numberSteps,1);
FinalError_Original = nan(numberSteps,1);
Improvement_Original = nan(numberSteps,1);
BlurredEdgeStrength_Original = nan(numberSteps,1);
ReconstructedEdgeStrength_Original = nan(numberSteps,1);
SharpEdgeStrength_Original = nan(numberSteps,1);
EdgeStrengthChange_Original = nan(numberSteps,1);
FinalRelativeIterateChange_Original = nan(numberSteps,1);
InitialObjective_Original = nan(numberSteps,1);
FinalObjective_Original = nan(numberSteps,1);
FinalAlpha_Original = nan(numberSteps,1);
RuntimeSeconds_Original = nan(numberSteps,1);

BlurredFile_Original = strings(numberSteps,1);
SharpFile_Original = strings(numberSteps,1);
OutputFile_Original = strings(numberSteps,1);

totalTimer_Original = tic;

%% Process selected HDC2021 steps

for resultIndex = 1:numberSteps

    step = selectedSteps(resultIndex);

    fprintf('\n');
    fprintf('========================================\n');
    fprintf('PROCESSING HDC2021 STEP %d\n',step);
    fprintf('SAMPLE %s\n',sampleLabel);
    fprintf('FONT %s\n',fontName);
    fprintf('========================================\n');


    %% Locate CAM02 blurred image and CAM01 sharp reference

    blurredPath = locate_hdc_image_original( ...
        datasetFolder, ...
        step, ...
        'CAM02', ...
        fontName, ...
        sampleNumber);

    sharpPath = locate_hdc_image_original( ...
        datasetFolder, ...
        step, ...
        'CAM01', ...
        fontName, ...
        sampleNumber);

    fprintf('CAM02: %s\n',blurredPath);
    fprintf('CAM01: %s\n',sharpPath);

    BlurredFile_Original(resultIndex) = string(blurredPath);
    SharpFile_Original(resultIndex) = string(sharpPath);


    %% Read complete images

    blurred_raw = imread(blurredPath);
    sharp_raw = imread(sharpPath);

    blurred_full = double(blurred_raw);
    sharp_full = double(sharp_raw);

    if ndims(blurred_full) == 3
        blurred_full = mean(blurred_full,3);
    end

    if ndims(sharp_full) == 3
        sharp_full = mean(sharp_full,3);
    end

    if ~isequal(size(blurred_full),size(sharp_full))
        error( ...
            ['CAM01 and CAM02 dimensions do not match for Step %d. ' ...
             'CAM02 = %d x %d, CAM01 = %d x %d.'], ...
            step, ...
            size(blurred_full,1),size(blurred_full,2), ...
            size(sharp_full,1),size(sharp_full,2));
    end

    [nRows,nCols] = size(blurred_full);

    fprintf('Full image dimensions: %d x %d\n',nRows,nCols);


    %% Prepare image exactly as original UNIMORE main.m

    % Original code assumes 16-bit HDC input and rescales [0,65535]
    % to the solver intensity interval [0,255].
    gn = blurred_full / 65535 * 255;


    %% Define original UNIMORE finite-difference operators

    grad1 = @(y)[diff(y,1,2), -y(:,end)];
    grad2 = @(y)[diff(y); -y(end,:)];

    div = @(x1,x2)( ...
        [-x1(:,1), -diff(x1(:,1:nCols),1,2)] + ...
        [-x2(1,:); -diff(x2(1:nRows,:))] );


    %% Estimate original UNIMORE data-fidelity weight rho

    dx1 = grad1(gn);
    dx2 = grad2(gn);

    densq = sqrt( ...
        dx1.^2 + ...
        dx2.^2 + ...
        delta_Original^2);

    modifiedTV_Original = ...
        sum(densq(:)) - ...
        nRows*nCols*delta_Original;

    rho_Original = ...
        0.7 * modifiedTV_Original / ...
        (sigma_Original^2 * nRows * nCols);


    %% Select original category-dependent disk PSF

    Npsf_Original = original_psf_size(step);
    radius_Original = floor(Npsf_Original/2);

    [X,Y] = meshgrid( ...
        -radius_Original:radius_Original);

    P_Original = zeros(Npsf_Original);
    P_Original( ...
        X.^2 + Y.^2 <= radius_Original^2) = 1;
    P_Original = P_Original / sum(P_Original(:));


    %% Define original zero-boundary blur and adjoint operators

    A_Original = @(x) ...
        conv2(x,P_Original,'same');

    AT_Original = @(x) ...
        conv2(x,rot90(P_Original,2),'same');


    %% Run original UNIMORE SGP-TV reconstruction

    fprintf('\nStarting original UNIMORE reconstruction for Step %d...\n',step);

    reconstructionTimer_Original = tic;

    [reconstruction_255, ...
     TimeCost_Original, ...
     Primal_Original, ...
     AlphaHistory_Original, ...
     ~, ...
     RelativeIterateChangeHistory_Original] = ...
        SGP_TVdelta_original_embedded( ...
        A_Original, ...
        AT_Original, ...
        gn, ...
        rho_Original, ...
        delta_Original, ...
        lowerBound_Original, ...
        upperBound_Original, ...
        grad1, ...
        grad2, ...
        div, ...
        maxIterations_Original, ...
        tolerance_Original, ...
        verboseOriginal, ...
        lineSearchMemory_Original, ...
        []);

    runtime_Original = toc(reconstructionTimer_Original);


    %% Extract solver diagnostics

    iterations_Original = ...
        numel(Primal_Original) - 1;

    initialObjective_Original = ...
        Primal_Original(1);

    finalObjective_Original = ...
        Primal_Original(end);

    finalAlpha_Original = ...
        AlphaHistory_Original(end);

    if isempty(RelativeIterateChangeHistory_Original)
        finalRelativeIterateChange_Original = NaN;
    else
        finalRelativeIterateChange_Original = ...
            RelativeIterateChangeHistory_Original(end);
    end


    %% Convert complete reconstruction to normalized evaluation scale

    % The solver reconstruction is on [0,255]. Convert it back to the
    % original HDC intensity scale, then normalize CAM01, CAM02, and the
    % reconstruction together to [0,1] using one common scale.
    reconstruction_full = ...
        min(max(reconstruction_255,0),255) / 255 * 65535;

    evaluationScale = max([ ...
        max(blurred_full(:)), ...
        max(sharp_full(:)), ...
        max(reconstruction_full(:))]);

    if evaluationScale <= 0
        error('Invalid full-image evaluation scale for Step %d.',step);
    end

    blurred_eval = blurred_full / evaluationScale;
    sharp_eval = sharp_full / evaluationScale;
    reconstruction_eval = reconstruction_full / evaluationScale;


    %% Calculate complete-image relative reconstruction errors

    initialError_Original = ...
        norm(blurred_eval(:) - sharp_eval(:)) / ...
        max(norm(sharp_eval(:)),eps);

    finalError_Original = ...
        norm(reconstruction_eval(:) - sharp_eval(:)) / ...
        max(norm(sharp_eval(:)),eps);

    improvement_Original = 100 * ...
        (initialError_Original - finalError_Original) / ...
        max(initialError_Original,eps);


    %% Calculate complete-image edge-strength diagnostics

    blurredEdgeStrength_Original = ...
        calculate_edge_strength_original(blurred_eval);

    reconstructedEdgeStrength_Original = ...
        calculate_edge_strength_original(reconstruction_eval);

    sharpEdgeStrength_Original = ...
        calculate_edge_strength_original(sharp_eval);

    edgeStrengthChange_Original = 100 * ...
        (reconstructedEdgeStrength_Original - ...
         blurredEdgeStrength_Original) / ...
        max(abs(blurredEdgeStrength_Original),eps);


    %% Save complete reconstruction

    stepOutputFolder = fullfile( ...
        finalOutputFolder, ...
        sprintf('%s_%s_step_%02d_sample_%s_OUTPUT', ...
        applicationName,fontName,step,sampleLabel));

    if ~exist(stepOutputFolder,'dir')
        mkdir(stepOutputFolder);
    end

    reconstructedName_Original = sprintf( ...
        '%s_%s_step_%02d_sample_%s_FULL.png', ...
        applicationName, ...
        fontName, ...
        step, ...
        sampleLabel);

    reconstructedPath_Original = fullfile( ...
        stepOutputFolder, ...
        reconstructedName_Original);

    reconstruction_uint8 = uint8( ...
        round(min(max(reconstruction_255,0),255)));

    imwrite( ...
        cat(3, ...
        reconstruction_uint8, ...
        reconstruction_uint8, ...
        reconstruction_uint8), ...
        reconstructedPath_Original);

    OutputFile_Original(resultIndex) = ...
        string(reconstructedPath_Original);


    %% Store numerical results

    Iterations_Original(resultIndex) = ...
        iterations_Original;

    Rho_Original(resultIndex) = ...
        rho_Original;

    NPSF_Original(resultIndex) = ...
        Npsf_Original;

    PSFRadius_Original(resultIndex) = ...
        radius_Original;

    InitialError_Original(resultIndex) = ...
        initialError_Original;

    FinalError_Original(resultIndex) = ...
        finalError_Original;

    Improvement_Original(resultIndex) = ...
        improvement_Original;

    BlurredEdgeStrength_Original(resultIndex) = ...
        blurredEdgeStrength_Original;

    ReconstructedEdgeStrength_Original(resultIndex) = ...
        reconstructedEdgeStrength_Original;

    SharpEdgeStrength_Original(resultIndex) = ...
        sharpEdgeStrength_Original;

    EdgeStrengthChange_Original(resultIndex) = ...
        edgeStrengthChange_Original;

    FinalRelativeIterateChange_Original(resultIndex) = ...
        finalRelativeIterateChange_Original;

    InitialObjective_Original(resultIndex) = ...
        initialObjective_Original;

    FinalObjective_Original(resultIndex) = ...
        finalObjective_Original;

    FinalAlpha_Original(resultIndex) = ...
        finalAlpha_Original;

    RuntimeSeconds_Original(resultIndex) = ...
        runtime_Original;


    %% Save detailed diagnostics for current step

    if saveStepDiagnostics

        diagnosticsPath_Original = fullfile( ...
            stepOutputFolder, ...
            sprintf( ...
            '%s_%s_step_%02d_sample_%s_diagnostics.mat', ...
            applicationName,fontName,step,sampleLabel));

        save( ...
            diagnosticsPath_Original, ...
            'reconstruction_255', ...
            'TimeCost_Original', ...
            'Primal_Original', ...
            'AlphaHistory_Original', ...
            'RelativeIterateChangeHistory_Original', ...
            'rho_Original', ...
            'Npsf_Original', ...
            'radius_Original', ...
            'P_Original', ...
            'initialError_Original', ...
            'finalError_Original', ...
            'improvement_Original', ...
            'blurredEdgeStrength_Original', ...
            'reconstructedEdgeStrength_Original', ...
            'sharpEdgeStrength_Original', ...
            'edgeStrengthChange_Original', ...
            'runtime_Original', ...
            'blurredPath', ...
            'sharpPath', ...
            'reconstructedPath_Original');
    end


    %% Display comparison figure

    if showComparisonFigures

        figure;

        tiledlayout( ...
            1,3, ...
            'TileSpacing','compact', ...
            'Padding','compact');

        nexttile;
        imagesc(blurred_eval);
        axis image off;
        colormap gray;
        title({ ...
            'CAM02 Blurred - Full Image', ...
            sprintf('Error = %.5f',initialError_Original)});

        nexttile;
        imagesc(reconstruction_eval);
        axis image off;
        colormap gray;
        title({ ...
            'Original UNIMORE - Full Image', ...
            sprintf('Error = %.5f',finalError_Original)});

        nexttile;
        imagesc(sharp_eval);
        axis image off;
        colormap gray;
        title('CAM01 Sharp - Full Image');

        sgtitle(sprintf( ...
            'HDC2021 Step %d - Sample %04d - Original UNIMORE', ...
            step,sampleNumber));
    end


    %% Print current step results

    fprintf('\n');
    fprintf('STEP %d ORIGINAL UNIMORE RESULTS\n',step);
    fprintf('----------------------------------------\n');
    fprintf('Iterations:                    %d\n',iterations_Original);
    fprintf('rho:                           %.10g\n',rho_Original);
    fprintf('Npsf:                          %d\n',Npsf_Original);
    fprintf('PSF radius:                    %d\n',radius_Original);
    fprintf('Initial full-image error:      %.8f\n',initialError_Original);
    fprintf('Final full-image error:        %.8f\n',finalError_Original);
    fprintf('Improvement from blurred:      %.4f %%\n',improvement_Original);
    fprintf('Blurred edge strength:         %.8f\n',blurredEdgeStrength_Original);
    fprintf('Reconstructed edge strength:   %.8f\n',reconstructedEdgeStrength_Original);
    fprintf('Sharp edge strength:           %.8f\n',sharpEdgeStrength_Original);
    fprintf('Edge strength change:          %.4f %%\n',edgeStrengthChange_Original);
    fprintf('Final relative iterate change: %.12e\n',finalRelativeIterateChange_Original);
    fprintf('Initial objective:             %.8e\n',initialObjective_Original);
    fprintf('Final objective:               %.8e\n',finalObjective_Original);
    fprintf('Final alpha:                   %.8e\n',finalAlpha_Original);
    fprintf('Runtime:                       %.2f seconds\n',runtime_Original);
    fprintf('Saved full reconstruction:     %s\n',reconstructedPath_Original);
end


%% Total runtime

totalRuntime_Original = toc(totalTimer_Original);


%% Create final original UNIMORE results table

results_Original = table( ...
    Step_Original, ...
    Iterations_Original, ...
    Rho_Original, ...
    NPSF_Original, ...
    PSFRadius_Original, ...
    InitialError_Original, ...
    FinalError_Original, ...
    Improvement_Original, ...
    BlurredEdgeStrength_Original, ...
    ReconstructedEdgeStrength_Original, ...
    SharpEdgeStrength_Original, ...
    EdgeStrengthChange_Original, ...
    FinalRelativeIterateChange_Original, ...
    InitialObjective_Original, ...
    FinalObjective_Original, ...
    FinalAlpha_Original, ...
    RuntimeSeconds_Original, ...
    BlurredFile_Original, ...
    SharpFile_Original, ...
    OutputFile_Original);


%% Display final results

fprintf('\n');
fprintf('========================================\n');
fprintf('FINAL ORIGINAL UNIMORE RESULTS - ALL STEPS\n');
fprintf('FULL-IMAGE EVALUATION\n');
fprintf('========================================\n\n');

disp(results_Original);

fprintf('\nTotal original UNIMORE batch runtime: %.2f seconds\n', ...
    totalRuntime_Original);

fprintf('Total original UNIMORE batch runtime: %.2f minutes\n', ...
    totalRuntime_Original/60);

fprintf('Total original UNIMORE batch runtime: %.2f hours\n', ...
    totalRuntime_Original/3600);


%% Save final results table

resultsMATPath_Original = fullfile( ...
    finalOutputFolder, ...
    sprintf( ...
    '%s_%s_sample_%s_selected_steps_%s_results.mat', ...
    applicationName,fontName,sampleLabel,stepListLabel));

save( ...
    resultsMATPath_Original, ...
    'results_Original', ...
    'totalRuntime_Original', ...
    'selectedSteps', ...
    'sampleNumber', ...
    'sampleLabel', ...
    'fontName', ...
    'applicationName');

resultsCSVPath_Original = fullfile( ...
    finalOutputFolder, ...
    sprintf( ...
    '%s_%s_sample_%s_selected_steps_%s_results.csv', ...
    applicationName,fontName,sampleLabel,stepListLabel));

writetable( ...
    results_Original, ...
    resultsCSVPath_Original);

fprintf('\nFinal MAT results saved to:\n%s\n', ...
    resultsMATPath_Original);

fprintf('\nFinal CSV results saved to:\n%s\n', ...
    resultsCSVPath_Original);

fprintf('\n========================================\n');
fprintf('ORIGINAL UNIMORE BATCH APPLICATION COMPLETE\n');
fprintf('========================================\n');


%% ================================================================
% Local function: Locate HDC image
% ================================================================

function imagePath = locate_hdc_image_original( ...
    datasetFolder, ...
    step, ...
    cameraName, ...
    fontName, ...
    sampleNumber)

sampleToken = sprintf('*sample_%04d*.tif',sampleNumber);

candidateFiles = dir( ...
    fullfile( ...
    datasetFolder, ...
    '**', ...
    sampleToken));

matchingPaths = strings(0,1);

for i = 1:length(candidateFiles)

    candidatePath = fullfile( ...
        candidateFiles(i).folder, ...
        candidateFiles(i).name);

    candidatePathLower = lower(candidatePath);
    candidateNameLower = lower(candidateFiles(i).name);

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
% Local function: Original category-dependent PSF size
% ================================================================

function Npsf = original_psf_size(step)

switch step
    case 0
        Npsf = 7;
    case 1
        Npsf = 7;
    case 2
        Npsf = 9;
    case 3
        Npsf = 9;
    case 4
        Npsf = 15;
    case 5
        Npsf = 23;
    case 6
        Npsf = 57;
    otherwise
        Npsf = 95;
end

end


%% ================================================================
% Local function: Full-image edge strength
% ================================================================

function edgeStrength = calculate_edge_strength_original(x)

% Use the same RMS gradient-magnitude definition used in the improved
% attempt so edge-strength values can be compared consistently.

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
% Embedded original UNIMORE SGP-TV solver
% ================================================================

function [x,TimeCost,Primal,alpha_vec,err,varargout] = ...
    SGP_TVdelta_original_embedded( ...
    A, AT, gn, rho, delta, xmin, xmax, ...
    grad1, grad2, div, NIT, tol, verbose, M, obj, varargin)

% This is the original UNIMORE SGP_TVdelta numerical procedure embedded
% into this application so no external main.m or SGP_TVdelta.m file is
% required. Diagnostic outputs are exposed, but the reconstruction update
% equations are unchanged.

nobj = length(obj);
err = [];
normobj = zeros(nobj,1);

for i = 1:nobj
    normobj(i) = norm(obj{i}(:));
    err{i} = zeros(NIT+1,1); %#ok<AGROW>
end

tolf = 0;

Primal = zeros(NIT+1,1);
TimeCost = zeros(NIT+1,1);
kkt_vec = zeros(NIT,1);
alpha_vec = zeros(NIT+1,1);

[n,m] = size(gn);

% Original SGP parameters.
gamma = 1e-4;
beta = 0.4;
Fold = -1e30 * ones(M,1);
alpha_min = 1e-5;
alpha_max = 1e3;
Malpha = 3;
Valpha = 1e30 * ones(Malpha,1);
tau = 0.5;
soglia_X_low = 1e-10;
soglia_X_upp = 1e10;
alpha = 1.3;
d2 = delta^2;

% Initial feasible reconstruction.
x = min(max(gn,xmin),xmax);

% Initial TV and gradient.
dx1 = grad1(x);
dx2 = grad2(x);
densq = sqrt(dx1.^2 + dx2.^2 + d2);
TV = sum(densq(:));
g_TV = div(dx1./densq, dx2./densq);

% Initial data-fidelity term and complete gradient.
Ax = A(x);
fv = 0.5*rho*norm(Ax(:)-gn(:))^2 + TV;
ATAx = AT(Ax);
ATg = AT(gn);
g_KL = ATAx - ATg;
g = rho*g_KL + g_TV;

Primal(1) = fv;
alpha_vec(1) = alpha;

for i = 1:nobj
    err{i}(1) = norm(obj{i}(:)-x(:))/normobj(i);
end

if verbose
    fprintf('\nInitial: Primal=%8.3e',Primal(1));
    for i = 1:nobj
        fprintf(' err{%g} %g',i,err{i}(1));
    end
end

TimeCost(1) = 0;
t0 = cputime;

% Initial diagonal scaling.
V_R = x.*( ...
    2./densq + ...
    1./[densq(n,:); densq(1:n-1,:)] + ...
    1./[densq(:,m) densq(:,1:m-1)]);

Xscale = x./(rho*ATAx + V_R + sqrt(eps));
Xscale(Xscale < soglia_X_low) = soglia_X_low;
Xscale(Xscale > soglia_X_upp) = soglia_X_upp;
Dscale = 1./Xscale;

itr = 0;

for itr = 1:NIT

    Valpha(1:Malpha-1) = Valpha(2:Malpha);
    Fold(1:M-1) = Fold(2:M);
    Fold(M) = fv;

    % Scaled projected-gradient direction.
    y = x - alpha*Xscale.*g;
    y = min(max(y,xmin),xmax);
    d = y - x;
    Ad = A(d);
    gd = sum(dot(d,g));

    % Armijo backtracking.
    lam = 1;
    fcontinue = 1;
    fr = max(Fold);

    while fcontinue

        xplus = x + lam*d;
        Axplus = Ax + lam*Ad;

        dx1 = grad1(xplus);
        dx2 = grad2(xplus);
        densq = sqrt(dx1.^2 + dx2.^2 + d2);
        TV = sum(densq(:));

        fv = 0.5*rho*norm(Axplus(:)-gn(:))^2 + TV;

        if (fv <= fr + gamma*lam*gd || lam < 1e-12)

            x = xplus;
            sk = lam*d;
            Ax = Axplus;

            g_TV = div(dx1./densq,dx2./densq);
            ATAx = AT(Ax);
            g_KL = ATAx - ATg;
            gtemp = rho*g_KL + g_TV;
            yk = gtemp - g;
            g = gtemp;

            fcontinue = 0;
        else
            lam = lam*beta;
        end
    end

    % Update diagonal scaling.
    V_R = x.*( ...
        2./densq + ...
        1./[densq(n,:); densq(1:n-1,:)] + ...
        1./[densq(:,m) densq(:,1:m-1)]);

    Xscale = x./(rho*ATAx + V_R + sqrt(eps));
    Xscale(Xscale < soglia_X_low) = soglia_X_low;
    Xscale(Xscale > soglia_X_upp) = soglia_X_upp;
    Dscale = 1./Xscale;

    % Scaled Barzilai-Borwein step lengths.
    sk2 = sk.*Dscale;
    yk2 = yk.*Xscale;

    bk = sum(dot(sk2,yk));
    ck = sum(dot(yk2,sk));

    if bk <= 0
        alpha1 = alpha_max;
    else
        alpha1BB = sum(dot(sk2,sk2))/bk;
        alpha1 = min(alpha_max,max(alpha_min,alpha1BB));
    end

    if ck <= 0
        alpha2 = alpha_max;
    else
        alpha2BB = ck/sum(dot(yk2,yk2));
        alpha2 = min(alpha_max,max(alpha_min,alpha2BB));
    end

    Valpha(Malpha) = alpha2;

    if alpha2/alpha1 < tau
        alpha = min(Valpha);
        tau = tau*0.9;
    else
        alpha = alpha1;
        tau = tau*1.1;
    end

    % Store diagnostics.
    Primal(itr+1) = fv;
    TimeCost(itr+1) = cputime-t0;
    alpha_vec(itr+1) = alpha;

    for i = 1:nobj
        err{i}(itr+1) = ...
            norm(obj{i}(:)-x(:))/normobj(i);
    end

    if verbose
        fprintf('\n%4d): f(x)=%g  alpha %g norm d %g', ...
            itr,Primal(itr+1),alpha,norm(d(:)));

        for i = 1:nobj
            fprintf(' err{%g} %g',i,err{i}(itr+1));
        end
    end

    % Original relative iterate-change stopping criterion.
    kkt_vec(itr) = norm(sk(:))/norm(x(:));

    if tolf && fv <= tolf
        break;
    end

    if kkt_vec(itr) < tol
        break;
    end
end

Primal(itr+2:end) = [];

for i = 1:nobj
    err{i}(itr+2:end) = [];
end

alpha_vec(itr+2:end) = [];
TimeCost(itr+2:end) = [];

if nargout >= 6
    varargout{1} = kkt_vec(1:itr);
end

if verbose
    fprintf('\n');
end

end
