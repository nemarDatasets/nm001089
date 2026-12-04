%% Zhu_01_preprocess_rest_BIDS.m
%
% Shareable version of the ASR/AMICA preprocessing pipeline.
%
% This script does NOT conduct resampling, filtering, or task-period removal --
% those steps are already reflected in the shared BIDS data. This
% script starts from channel removal and proceeds through the full
% cleaning pipeline (ASR, interpolation, average reference, AMICA,
% dipole fitting, IC classification/rejection, epoching, and
% division by condition).
%
% Output is saved following the BIDS "derivatives" convention:
%
%   bidsRoot/derivatives/preprocessed/
%     sub-01/eeg/
%       sub-01_task-rest_desc-remCh_eeg.set
%       sub-01_task-rest_desc-ASR_eeg.set
%       sub-01_task-rest_desc-averef_eeg.set
%       sub-01_task-rest_desc-AMICA_eeg.set
%       sub-01_task-rest_desc-AMICArej_eeg.set
%       sub-01_task-rest_desc-epoched_eeg.set
%       sub-01_task-EC1_desc-cleaned_eeg.set
%       sub-01_task-EC2_desc-cleaned_eeg.set
%       sub-01_task-EC3_desc-cleaned_eeg.set
%       sub-01_report.mat
%
% Requirements: EEGLAB with the following plugins installed:
%   - clean_rawdata()  (ASR)
%   - AMICA            (runamica15, loadmodout15)
%   - dipfit / fitTwoDipoles
%   - ICLabel


clear;

%% ======================= SETTINGS (EDIT THESE) =========================

% Path to your local EEGLAB installation. EDIT to match your own
% environment.
eeglabPath = fileparts(which('eeglab'));

% Path to the BIDS-formatted dataset produced by
% extract_rest_and_convert_to_BIDS.m (the folder that directly contains
% the sub-01, sub-02, ... folders).
bidsRoot = pwd;

% Where processed (derivative) data will be written. Following the BIDS
% "derivatives" convention, this is a subfolder of bidsRoot.
derivRoot = fullfile(bidsRoot, 'derivatives', 'preprocessed');

% --- Parameters (identical to the original pipeline; used here only
%     for filename labeling and for the epoching/condition-division
%     steps -- resampling and filtering themselves are NOT re-applied,
%     as they were already applied before the data were shared) ---
lowcut  = 1;    % Hz, high-pass cutoff (for filename labeling only)
highcut = 45;   % Hz, low-pass cutoff (for filename labeling only)

condName = {'EC1', 'EC2', 'EC3'};
trig     = {'S111', 'S131', 'S151'};
RestDuration  = 5;                   % minutes
epochDuration = RestDuration * 60;   % seconds

%% ======================= END OF SETTINGS ===============================

% Start EEGLAB
restoredefaultpath;
addpath(eeglabPath);
[ALLEEG, EEG, CURRENTSET, ALLCOM] = eeglab;

%% Auto-detect participants from the BIDS dataset (sub-* folders)
d = dir(fullfile(bidsRoot, 'sub-*'));
d = d([d.isdir]);
subjs = {d.name};
fprintf('Found %d participants in %s\n', length(subjs), bidsRoot);

%% Main loop
for s = 1:length(subjs)

    subjID = subjs{s};
    disp(subjID);

    destFolder = fullfile(derivRoot, subjID, 'eeg');
    if ~exist(destFolder, 'dir')
        mkdir(destFolder);
    end

    %% Load the BIDS resting-state file (already resampled, filtered,
    %% and restricted to EC1+EC2+EC3 concatenated; task periods
    %% already removed)
    srcFolder = fullfile(bidsRoot, subjID, 'eeg');
    srcFile   = sprintf('%s_task-rest_eeg.set', subjID);
    EEG = pop_loadset('filename', srcFile, 'filepath', srcFolder);
    [ALLEEG, EEG, CURRENTSET] = eeg_store(ALLEEG, EEG, 0);

    %% remove channel
    EEG = pop_select(EEG, 'nochannel', {'RVEOG'});
    EEG = eeg_checkset(EEG);

    %% Import channel info (template for dipole fitting)
    EEG = pop_chanedit(EEG, 'lookup', [eeglabPath 'plugins\dipfit\standard_BEM\elec\standard_1005.elc']);
    [ALLEEG, EEG] = eeg_store(ALLEEG, EEG, CURRENTSET);

    %% Keep original EEG for later channel-count comparison / interpolation
    originalEEG = EEG;

    %% Apply clean_rawdata() to reject bad channels and correct
    %% continuous data using Artifact Subspace Reconstruction (ASR)
    EEG = clean_rawdata(EEG, 5, -1, 0.85, -1, 20, -1);
    EEG = eeg_checkset(EEG);
    EEG = pop_saveset(EEG, 'filename', sprintf('%s_task-rest_desc-ASR_eeg.set', subjID), ...
        'filepath', destFolder);
    [ALLEEG, EEG] = eeg_store(ALLEEG, EEG, CURRENTSET);
    EEG = eeg_checkset(EEG);

    % save report (number of channels removed by clean_rawdata)
    delch = originalEEG.nbchan - EEG.nbchan; %#ok<NASGU>
    save(fullfile(destFolder, sprintf('%s_report.mat', subjID)), 'delch');

    %% Interpolate all the removed channels
    if EEG.nbchan ~= originalEEG.nbchan
        EEG = pop_interp(EEG, originalEEG.chanlocs, 'spherical');
    end

    %% Re-reference to average
    EEG.nbchan = EEG.nbchan + 1;
    EEG.data(end+1, :) = zeros(1, EEG.pnts);
    EEG.chanlocs(1, EEG.nbchan).labels = 'initialReference';
    EEG = pop_reref(EEG, []);
    EEG = pop_select(EEG, 'nochannel', {'initialReference'});
    EEG = pop_saveset(EEG, 'filename', sprintf('%s_task-rest_desc-averef_eeg.set', subjID), ...
        'filepath', destFolder);

    %% Run AMICA using calculated data rank with 'pcakeep' option
    if isfield(EEG.etc, 'clean_channel_mask')
        dataRank = min([rank(double(EEG.data')) sum(EEG.etc.clean_channel_mask)]);
    else
        dataRank = rank(double(EEG.data'));
    end
    amicaOutDir = fullfile(destFolder, sprintf('%s_task-rest_desc-AMICA', subjID));
    runamica15(EEG.data, 'num_chans', EEG.nbchan, ...
        'outdir', amicaOutDir, ...
        'pcakeep', dataRank, 'num_models', 1, ...
        'do_reject', 1, 'numrej', 15, 'rejsig', 3, 'rejint', 1);
    EEG.etc.amica = loadmodout15(amicaOutDir);
    EEG.etc.amica.S = EEG.etc.amica.S(1:EEG.etc.amica.num_pcs, :); % Weirdly, I saw size(S,1) be larger than rank. This process does not hurt anyway.
    EEG.icaweights = EEG.etc.amica.W;
    EEG.icasphere  = EEG.etc.amica.S;
    EEG = eeg_checkset(EEG, 'ica');
    EEG = pop_saveset(EEG, 'filename', sprintf('%s_task-rest_desc-AMICA_eeg.set', subjID), ...
        'filepath', destFolder);

    %% Dipole fitting
    % NOTE: channel layout may differ across acquisition setups, so
    % 'coord_transform' below should be (re-)derived from the GUI on
    % one of your own datasets if needed ('Head model and settings',
    % then type 'eegh' to obtain the 9 'coord_transform' parameters).
    coordinateTransformParameters = [0 0 0 0 0 -1.5708 1 1 1];

    templateChannelFilePath = '[EEGLABroot]/eeglab/plugins/dipfit/standard_BEM/elec/standard_1005.elc';
    hdmFilePath             = '[EEGLABroot]/eeglab/plugins/dipfit/standard_BEM/standard_vol.mat';
    EEG = pop_dipfit_settings(EEG, 'hdmfile', hdmFilePath, 'coordformat', 'MNI', ...
        'mrifile', '[EEGLABroot]/eeglab/plugins/dipfit/standard_BEM/standard_mri.mat', ...
        'chanfile', templateChannelFilePath, 'coord_transform', coordinateTransformParameters, ...
        'chansel', 1:EEG.nbchan);
    EEG = pop_multifit(EEG, 1:EEG.nbchan, 'threshold', 100, 'dipplot', 'off', 'plotopt', {'normlen' 'on'});

    [ALLEEG, EEG] = eeg_store(ALLEEG, EEG, CURRENTSET);
    EEG = eeg_checkset(EEG);
    EEG = pop_saveset(EEG, 'filename', sprintf('%s_task-rest_desc-AMICA_eeg.set', subjID), ...
        'filepath', destFolder);

    % Search for and estimate symmetrically constrained bilateral dipoles
    EEG = fitTwoDipoles(EEG, 'LRR', 35);
    [ALLEEG, EEG] = eeg_store(ALLEEG, EEG, CURRENTSET);
    EEG = eeg_checkset(EEG);
    EEG = pop_saveset(EEG, 'filename', sprintf('%s_task-rest_desc-AMICA_eeg.set', subjID), ...
        'filepath', destFolder);

    %% IC rejection
    EEG = iclabel(EEG, 'default');
    brainIdx  = find(EEG.etc.ic_classification.ICLabel.classifications(:, 1) >= 0.7);
    rvList    = [EEG.dipfit.model.rv];
    goodRvIdx = find(rvList < 0.15);
    goodIcIdx = intersect(brainIdx, goodRvIdx);
    EEG = pop_subcomp(EEG, goodIcIdx, 0, 1);

    [ALLEEG, EEG] = eeg_store(ALLEEG, EEG, CURRENTSET);
    EEG = eeg_checkset(EEG);
    EEG = pop_saveset(EEG, 'filename', sprintf('%s_task-rest_desc-AMICArej_eeg.set', subjID), ...
        'filepath', destFolder);

    %% Epoch
    EEG = pop_loadset('filename', sprintf('%s_task-rest_desc-AMICArej_eeg.set', subjID), ...
        'filepath', destFolder);
    EEG = eeg_checkset(EEG);
    EEG = pop_epoch(EEG, trig, [-0.01 epochDuration], 'newname', sprintf('%s_Rest_ep', subjID), 'epochinfo', 'yes');

    [ALLEEG, EEG, CURRENTSET] = pop_newset(ALLEEG, EEG, 1, 'gui', 'off');
    EEG = eeg_checkset(EEG);
    EEG = pop_saveset(EEG, 'filename', sprintf('%s_task-rest_desc-epoched_eeg.set', subjID), ...
        'filepath', destFolder);
    [ALLEEG, EEG] = eeg_store(ALLEEG, EEG, CURRENTSET);

    %% Divide by condition (EC1 / EC2 / EC3)
    for num = 1:length(condName)
        EEG = pop_loadset('filename', sprintf('%s_task-rest_desc-epoched_eeg.set', subjID), ...
            'filepath', destFolder);
        EEG = eeg_checkset(EEG);
        [ALLEEG, EEG, CURRENTSET] = eeg_store(ALLEEG, EEG, 0);

        EEG = pop_selectevent(EEG, 'type', trig{1, num}, 'deleteevents', 'off', ...
            'deleteepochs', 'on', 'invertepochs', 'off');

        destName = sprintf('%s_task-%s_desc-cleaned_eeg', subjID, condName{1, num});
        [ALLEEG, EEG, CURRENTSET] = pop_newset(ALLEEG, EEG, CURRENTSET, ...
            'savenew', fullfile(destFolder, [destName '.set']), 'gui', 'off');
        EEG = eeg_checkset(EEG);
        [ALLEEG, EEG] = eeg_store(ALLEEG, EEG, CURRENTSET);
    end

end

disp('done.');
